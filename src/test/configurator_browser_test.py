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
