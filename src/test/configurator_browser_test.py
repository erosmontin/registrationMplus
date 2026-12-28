#!/usr/bin/env python3
"""Browser smoke tests for the local configurator and debug viewer.

Requires a Chromium-compatible browser. Set MPLUS_CHROME to select it.
"""
import html.parser
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
CHROME = os.environ.get('MPLUS_CHROME') or shutil.which('google-chrome') or shutil.which('chromium')
if os.environ.get('MPLUS_REQUIRE_BROWSER') == '1' and not CHROME:
    raise RuntimeError('Browser validation requires Chromium; set MPLUS_CHROME to its executable')


class ResultParser(html.parser.HTMLParser):
    def __init__(self):
        super().__init__(); self.capture = False; self.result = ''
    def handle_starttag(self, tag, attrs):
        if tag == 'pre' and dict(attrs).get('id') == 'automated-test-result': self.capture = True
    def handle_endtag(self, tag):
        if tag == 'pre' and self.capture: self.capture = False
    def handle_data(self, data):
        if self.capture: self.result += data


def browser_run(page, script):
    with tempfile.TemporaryDirectory(prefix='mplus-ui-browser-') as tmp:
        path = Path(tmp)/'test.html'
        text = page.read_text()
        injection = '<script>async function runSmoke(){try{'+script+'''\n} catch(e){return {error:String(e.stack||e)}}}
        runSmoke().then(r=>{let p=document.createElement('pre');p.id='automated-test-result';p.textContent=JSON.stringify(r);document.body.appendChild(p)});</script>'''
        path.write_text(text.replace('</body>', injection+'</body>'))
        process = subprocess.run([CHROME,'--headless','--no-sandbox','--disable-gpu','--disable-extensions',
                                  '--no-first-run','--virtual-time-budget=4000', '--user-data-dir='+str(Path(tmp)/'profile'),
                                  '--dump-dom',path.as_uri()], capture_output=True, text=True, timeout=30, check=True)
        parser=ResultParser(); parser.feed(process.stdout)
        if not parser.result: raise AssertionError('Browser did not return test results: '+process.stderr[-1000:])
        result=json.loads(parser.result)
        if 'error' in result: raise AssertionError(result['error'])
        return result


@unittest.skipUnless(CHROME, 'Chromium-compatible browser is unavailable')
class BrowserWorkflow(unittest.TestCase):
    def test_cp_shape_command_builder_defaults_and_shell_quoting(self):
        result = browser_run(ROOT/'cp_shape_configurator.html', r'''
          const check=(x,msg)=>{if(!x)throw Error(msg)};
          check(document.querySelector('#bones').tagName==='SELECT','bones is not a select');
          check(document.querySelector('#folds').tagName==='SELECT','folds is not a select');
          check(document.querySelector('#distanceBandMm').value==='6','distance band default');
          check(document.querySelector('#components').value==='5','PCA default');
          const identity=document.querySelector('#identityConfirmed');identity.value='yes';identity.dispatchEvent(new Event('input',{bubbles:true}));
          check(document.querySelector('#linux').value.includes('--identity-confirmed'),'identity confirmation absent');
          const out=document.querySelector('#output');out.value="runs/shape's comparison";out.dispatchEvent(new Event('input',{bubbles:true}));
          let bones=document.querySelector('#bones');bones.value='acetabulum';bones.dispatchEvent(new Event('input',{bubbles:true}));
          check(!document.querySelector('#linux').value.includes('--execute'),'preparation executes unexpectedly');
          check(document.querySelector('#owner').value.includes('--execute'),'owner command absent');
          check(document.querySelector('#windows').value.startsWith("& 'wsl.exe' '--exec'"),'PowerShell WSL invocation absent');
          return {linux:document.querySelector('#linux').value,windows:document.querySelector('#windows').value};
        ''')
        command = shlex.split(result['linux'])
        self.assertEqual(command[command.index('--out')+1], "runs/shape's comparison")
        self.assertEqual(command[command.index('--bones')+1:command.index('--sides')], ['acetabulum'])
        self.assertIn("shape''s comparison", result['windows'])

    def test_shape_radiomics_roi_command_builder(self):
        result = browser_run(ROOT/'cp_shape_configurator.html', r'''
          const check=(x,msg)=>{if(!x)throw Error(msg)};
          check(document.querySelector('#roiModels').tagName==='SELECT','ROI model is not a select');
          check(document.querySelector('#roiPercentile').value==='90','ROI percentile default');
          check(document.querySelector('#roiOut').value==='runs/cp_shape_radiomics_roi_v2','ROI output default');
          check(document.querySelector('#roiRetained').value==='0.5','retention default');
          const out=document.querySelector('#roiOut');out.value="runs/roi's area";out.dispatchEvent(new Event('input',{bubbles:true}));
          const model=document.querySelector('#roiModels');model.value='L_acetabulum';model.dispatchEvent(new Event('input',{bubbles:true}));
          const discovery=document.querySelector('#roiDiscovery');discovery.value="study/training people.csv";discovery.dispatchEvent(new Event('input',{bubbles:true}));
          check(!document.querySelector('#roiLinux').value.includes('--execute'),'preparation executes masks');
          check(document.querySelector('#roiOwner').value.includes('--execute'),'owner command absent');
          check(document.querySelector('#roiWindows').value.startsWith("& 'wsl.exe' '--exec'"),'WSL invocation absent');
          return {linux:document.querySelector('#roiLinux').value,windows:document.querySelector('#roiWindows').value};
        ''')
        command = shlex.split(result['linux'])
        self.assertEqual(command[command.index('--out')+1], "runs/roi's area")
        self.assertEqual(command[command.index('--models')+1:], ['L_acetabulum'])
        self.assertEqual(command[command.index('--discovery-csv')+1], 'study/training people.csv')
        self.assertIn("roi''s area", result['windows'])

    def test_roi_surface_stage_controls_and_handoff_configuration(self):
        result = browser_run(ROOT/'mplus_configurator.html', r'''
          const check=(x,msg)=>{if(!x)throw Error(msg)};
          config=initialConfig();config.inputs={fixed:'fixed.nii',moving:'moving.nii',fixed_labels:'fixed_roi.nii',moving_labels:'moving_roi.nii'};
          config.stages=[];render();document.querySelector('#new-kind').value='roi_surface';addStage();
          check(config.stages[0].method==='roi_surface','surface stage absent');
          check(config.registration.deformation_quality.rollback,'rollback not enabled');
          const missing=document.querySelector('[data-nested="roi_surface.on_missing"]');
          check(missing.tagName==='SELECT'&&missing.value==='error','missing ROI policy is not a defaulted select');
          check(document.querySelector('[data-nested="roi_surface.points_per_label"]').value==='256','native points default missing');
          check(!document.querySelector('[data-nested="optimizer.type"]'),'unused image optimizer exposed');
          check(document.querySelector('[data-nested="grid.geometry"]').tagName==='SELECT','grid geometry is not a select');
          check(validate(),'valid surface configuration rejected');
          delete config.inputs.fixed_labels;delete config.inputs.moving_labels;render();check(!validate(),'missing required ROIs ignored');
          let e=document.querySelector('[data-nested="roi_surface.on_missing"]');e.value='skip';e.dispatchEvent(new Event('change',{bubbles:true}));check(validate(),'explicit skip not accepted');
          let method=document.querySelector('[data-stage-method]');method.value='image';method.dispatchEvent(new Event('change',{bubbles:true}));
          check(!config.stages[0].method&&document.querySelector('[data-nested="optimizer.type"]'),'image method switch failed');
          return {status:'passed'};
        ''')
        self.assertEqual(result['status'], 'passed')

    def test_optimizer_catalog_and_composed_scale_stage(self):
        result = browser_run(ROOT/'mplus_configurator.html', r'''
          const check=(x,msg)=>{if(!x)throw Error(msg)};
          const change=(selector,value)=>{let e=document.querySelector(selector);check(e,'missing '+selector);e.value=value;e.dispatchEvent(new Event('change',{bubbles:true}))};
          config.stages=[initialStage('rigid')];render();
          const options=[...document.querySelector('[data-nested="optimizer.type"]').options].map(x=>x.value);
          for(const kind of ['gradient_descent','amoeba','powell','frpr','one_plus_one','spsa','exhaustive','versor_rigid'])check(options.includes(kind),'optimizer absent '+kind);
          change('[data-nested="optimizer.type"]','gradient_descent');
          check(document.querySelector('[data-nested="optimizer.learning_rate"]'),'learning rate absent');
          check(!document.querySelector('[data-nested="optimizer.gradient_tolerance"]'),'unused GD gradient tolerance shown');
          check(document.querySelector('[data-stopping-mode="0"] option[value="motion"]').disabled,'unvalidated GD motion offered');
          config.stages=[initialStage('scale')];render();
          check(config.stages[0].linear_handoff==='compose','scale handoff');
          check(document.querySelector('[data-nested="linear_handoff"]').tagName==='SELECT','handoff is not a select');
          check(![...document.querySelector('[data-nested="optimizer.type"]').options].some(x=>x.value==='versor_rigid'),'versor offered for scale');
          config.stages=[{transform:'scale',levels:[{shrink:1,smoothing_mm:0}]}];render();
          check(document.querySelector('[data-nested="linear_handoff"]').value==='compose','imported scale default is not compose');
          config.stages=[initialStage('rigid')];config.stages[0].optimizer={type:'frpr',scales:'physical_shift'};render();
          check(document.querySelector('[data-nested="optimizer.method"]').tagName==='SELECT','FRPR method is not a select');
          document.querySelector('#new-kind').value='rigid';addStage();
          document.querySelector('[data-action="duplicate"]').click();
          check(new Set(config.stages.map(s=>s.name)).size===config.stages.length,'repeated stages have ambiguous names');
          return {status:'passed'};
        ''')
        self.assertEqual(result['status'], 'passed')

    def test_visible_stopping_and_paired_checkpoint_controls(self):
        result = browser_run(ROOT/'mplus_configurator.html', r'''
          const check=(x,msg)=>{if(!x)throw Error(msg)};
          const change=(selector,value)=>{let e=document.querySelector(selector);check(e,'missing '+selector);e.value=value;e.dispatchEvent(new Event('change',{bubbles:true}))};
          change('[data-stopping-mode="2"]','monitor');
          check(config.stages[2].convergence.enabled&&!config.stages[2].convergence.early_stop,'monitor changes stopping');
          change('[data-stopping-mode="2"]','motion');
          check(config.stages[2].convergence.early_stop,'motion not enabled');
          check(document.querySelector('[data-nested="convergence.motion_mm"]'),'motion threshold absent');
          change('[data-global="registration.deformation_quality.checkpoint_scope"]','stage_pairs');
          check(config.registration.bidirectional&&config.registration.deformation_quality.rollback,'paired rollback not enabled');
          check(safetyIssues().length===0,'valid stage-pair policy flagged');
          config.backward_stages=clone(config.stages);config.backward_stages[0].name='wrong';render();
          check(safetyIssues().some(x=>x.includes('matching unique stage names')),'bad pairing not explained');
          delete config.backward_stages;config.registration.symmetric=true;render();
          check(document.querySelector('[data-stopping-mode="2"] option[value="motion"]').disabled,'unsupported motion offered');
          check(safetyIssues().some(x=>x.includes('independent')),'joint restriction missing');
          return {status:'passed'};
        ''')
        self.assertEqual(result['status'], 'passed')

    def test_calibration_request_commands_and_metric_controls(self):
        result = browser_run(ROOT/'mplus_configurator.html', r'''
          const check=(x,msg)=>{if(!x)throw Error(msg)};
          const change=(key,value)=>{const e=document.querySelector('[data-calibration-option="'+key+'"]');e.value=value;e.dispatchEvent(new Event('change',{bubbles:true}))};
          config.inputs.fixed="/tmp/fixed's image.nii";config.inputs.moving='/tmp/moving $(literal).nii';
          config.inputs.fixed_labels='/tmp/fixed_roi.nii';config.inputs.moving_labels='/tmp/moving_roi.nii';
          config.registration.deformation_quality.tissues={'1':{minimum_dice:.9}};render();
          change('output',"/tmp/calibration's folder");change('profile','accurate');change('seconds','12');
          let automatic=calibrationConfiguration(),command=document.querySelector('#calibration-shell').value;
          check(!automatic.stages&&!automatic.preset,'automatic request retained expert stages');
          check(config.stages.length===3,'calibration mutated registration stages');
          check(automatic.registration.deformation_quality.tissues['1'].minimum_dice===.9,'owner thresholds lost');
          change('mode','expert');change('resume','true');
          let expert=calibrationConfiguration(),python=document.querySelector('#calibration-python').value;
          check(expert.stages.length===3&&!expert.calibration.automatic,'expert stages lost');
          check(document.querySelector('#calibration-shell').value.includes('--resume'),'resume missing');
          config.stages=[{transform:'rigid',metric:{mi:{weight:0},charbonnier:{weight:1,sampling:1}}}];render();
          check(document.querySelector('[data-nested="metric.charbonnier.delta"]'),'Charbonnier delta absent');
          check(!document.querySelector('[data-nested="metric.charbonnier.epsilon"]'),'unused Charbonnier epsilon shown');
          return {automatic,expert,command,python};
        ''')
        args = shlex.split(result['command'])
        self.assertEqual(args[1:3], ['-m', 'mplus.calibration'])
        self.assertEqual(args[3:5], ["/tmp/fixed's image.nii", '/tmp/moving $(literal).nii'])
        self.assertEqual(args[args.index('--output')+1], "/tmp/calibration's folder")
        self.assertEqual(result['automatic']['calibration']['maximum_candidates'], 3)
        self.assertEqual(result['automatic']['calibration']['budget_seconds'], 12)
        self.assertEqual(result['expert']['calibration']['profile'], 'expert')
        compile(result['python'], '<generated calibration Python>', 'exec')

    def test_configuration_and_safe_debug_commands(self):
        result = browser_run(ROOT/'mplus_configurator.html', r'''
          const check=(x,msg)=>{if(!x)throw Error(msg)};
          const change=(selector,value)=>{let e=document.querySelector(selector);check(e,'missing '+selector);e.value=value;e.dispatchEvent(new Event('change',{bubbles:true}))};
          check(config.stages.length===3,'initial stages');
          change('[data-global="registration.debug.enabled"]','true');
          check(config.registration.debug.enabled && config.registration.debug.directory==='registration_history','history enabling');
          config.inputs.fixed="/tmp/fixed's image.nii"; config.inputs.moving='/tmp/moving image.nii';
          config.inputs.fixed_labels='/tmp/fixed_roi.nii';config.inputs.moving_labels='/tmp/moving_roi.nii';
          config.registration.debug.directory="/tmp/history's folder";render();
          change('[data-render-option="outputDir"]',"/tmp/frames's folder");
          change('[data-render-option="sliceIndex"]','12');
          change('[data-render-option="windowLow"]','-5'); change('[data-render-option="windowHigh"]','125');
          change('[data-render-option="linuxDebug"]',"/tmp/tool's directory/mplus-debug");
          change('[data-render-option="windowsDebug"]',"C:\\tools' directory\\mplus-debug.exe");
          check(!('sliceIndex' in config.registration.debug),'render controls leaked into JSON');
          let command=document.querySelector('#debug-shell').value, ps=document.querySelector('#debug-powershell').value;
          let cfg=JSON.stringify(config);applyJSON(JSON.stringify({schema:'mplus.config',version:1,preset:'bspline',registration:{bidirectional:true}}));
          check(!('stages' in config)&&config.preset==='bspline','preset-only import');
          applyJSON(cfg);let section=[...document.querySelectorAll('details')].find(x=>x.querySelector(':scope > summary')?.textContent==='Direction, inverse and consistency');
          section.open=true;change('[data-global="registration.bidirectional"]','true');
          check([...document.querySelectorAll('details')].find(x=>x.querySelector(':scope > summary')?.textContent==='Direction, inverse and consistency').open,'panel state');
          return {command,ps,python:document.querySelector('#python-example').value};
        ''')
        command, gif = result['command'].splitlines()
        args = shlex.split(command)
        self.assertEqual(args[0], "/tmp/tool's directory/mplus-debug")
        self.assertEqual(args[1], "/tmp/history's folder")
        self.assertEqual(args[args.index('--out')+1], "/tmp/frames's folder")
        self.assertEqual(args[args.index('--fixed')+1], "/tmp/fixed's image.nii")
        self.assertEqual(args[args.index('--slice-index')+1], '12')
        self.assertEqual(args[args.index('--window')+1:args.index('--window')+3], ['-5','125'])
        self.assertIn('--roi-contours', args)
        self.assertIn("history''s folder", result['ps'])
        self.assertTrue(result['ps'].startswith("& 'C:\\tools'' directory\\mplus-debug.exe'"))
        self.assertEqual(shlex.split(gif)[-1], "/tmp/frames's folder/forward.gif")
        compile(result['python'], '<generated Mplus Python>', 'exec')

    def test_local_viewer_selection_and_navigation(self):
        result = browser_run(ROOT/'mplus_debug_viewer.html', r'''
          let data={schema:'mplus.debug.render.v1',source_status:'completed',source_history:'history',roi_overlay:'yes',warnings:[],frames:[
            {id:0,direction:'forward',stage:'rigid',stage_id:0,level:0,event:'stage_start',bmp:'a.bmp',objective:null,seconds:0},
            {id:1,direction:'forward',stage:'rigid',stage_id:0,level:1,event:'termination',png:'b.png',annotated_png:'b_annotated.png',objective:1.5,seconds:2}]};
          let files=new DataTransfer();files.items.add(new File([JSON.stringify(data)],'index.json',{type:'application/json'}));
          files.items.add(new File(['a'],'a.bmp',{type:'image/bmp'}));files.items.add(new File(['b'],'b.png',{type:'image/png'}));files.items.add(new File(['c'],'b_annotated.png',{type:'image/png'}));
          let loaded=new Promise(resolve=>window.addEventListener('mplus-debug-loaded',resolve,{once:true}));
          let folder=document.querySelector('#folder');folder.files=files.files;folder.dispatchEvent(new Event('change',{bubbles:true}));
          await loaded;let oldFile=document.querySelector('#detail-file').textContent;document.querySelector('#next').click();
          return {status:document.querySelector('#status').textContent,event:document.querySelector('#detail-event').textContent,
                  objective:document.querySelector('#detail-objective').textContent,visible:!document.querySelector('#image').hidden,
                  legend:!document.querySelector('#legend').hidden, oldFile, file:document.querySelector('#detail-file').textContent};
        ''')
        self.assertIn('Loaded 2 frames', result['status'])
        self.assertEqual(result['event'], 'termination')
        self.assertEqual(result['objective'], '1.5')
        self.assertTrue(result['visible'] and result['legend'])
        self.assertEqual(result['oldFile'], 'a.bmp')
        self.assertEqual(result['file'], 'b_annotated.png')


if __name__ == '__main__':
    unittest.main()
