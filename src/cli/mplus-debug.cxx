// Offline playback only. No registration or optimizer is invoked here.
#include "mplus/HistoryReplay.h"
#include "mplus/HistoryAnalysis.h"
#include "itkRGBPixel.h"
#include <set>
using Image=itk::Image<float,3>;using Labels=itk::Image<short,3>;
using RGB=itk::RGBPixel<unsigned char>;using Canvas=itk::Image<RGB,2>;
// Reuse the historical 1.3 bitmap font, with a separate annotated canvas.
void DrawHistoryText(Canvas * image,const std::string & text){
        static const unsigned char font[][5] = {
            {0x3E,0x51,0x49,0x45,0x3E}, // 0
            {0x00,0x42,0x7F,0x40,0x00}, // 1
            {0x42,0x61,0x51,0x49,0x46}, // 2
            {0x21,0x41,0x45,0x4B,0x31}, // 3
            {0x18,0x14,0x12,0x7F,0x10}, // 4
            {0x27,0x45,0x45,0x45,0x39}, // 5
            {0x3C,0x4A,0x49,0x49,0x30}, // 6
            {0x01,0x71,0x09,0x05,0x03}, // 7
            {0x36,0x49,0x49,0x49,0x36}, // 8
            {0x06,0x49,0x49,0x29,0x1E}, // 9
            {0x7E,0x11,0x11,0x11,0x7E}, // A 10
            {0x7F,0x49,0x49,0x49,0x36}, // B
            {0x3E,0x41,0x41,0x41,0x22}, // C
            {0x7F,0x41,0x41,0x22,0x1C}, // D
            {0x7F,0x49,0x49,0x49,0x41}, // E
            {0x7F,0x09,0x09,0x09,0x01}, // F
            {0x3E,0x41,0x49,0x49,0x7A}, // G
            {0x7F,0x08,0x08,0x08,0x7F}, // H
            {0x00,0x41,0x7F,0x41,0x00}, // I
            {0x20,0x40,0x41,0x3F,0x01}, // J
            {0x7F,0x08,0x14,0x22,0x41}, // K
            {0x7F,0x40,0x40,0x40,0x40}, // L
            {0x7F,0x02,0x0C,0x02,0x7F}, // M
            {0x7F,0x04,0x08,0x10,0x7F}, // N
            {0x3E,0x41,0x41,0x41,0x3E}, // O
            {0x7F,0x09,0x09,0x09,0x06}, // P
            {0x3E,0x41,0x51,0x21,0x5E}, // Q
            {0x7F,0x09,0x19,0x29,0x46}, // R
            {0x46,0x49,0x49,0x49,0x31}, // S
            {0x01,0x01,0x7F,0x01,0x01}, // T
            {0x3F,0x40,0x40,0x40,0x3F}, // U
            {0x1F,0x20,0x40,0x20,0x1F}, // V
            {0x3F,0x40,0x38,0x40,0x3F}, // W
            {0x63,0x14,0x08,0x14,0x63}, // X
            {0x07,0x08,0x70,0x08,0x07}, // Y
            {0x61,0x51,0x49,0x45,0x43}, // Z 35
            {0x00,0x60,0x60,0x00,0x00}, // . 36
            {0x08,0x08,0x08,0x08,0x08}, // - 37
            {0x08,0x08,0x3E,0x08,0x08}, // + 38
            {0x00,0x00,0x00,0x00,0x00}, // ' ' 39
            {0x00,0x36,0x36,0x00,0x00}, // : 40
        };

unsigned x=2,y=2;const auto size=image->GetLargestPossibleRegion().GetSize();for(char ch:text){if(x+5>=size[0]){x=2;y+=9;}if(y+7>=size[1])break;int index=ch>='0'&&ch<='9'?ch-'0':ch>='A'&&ch<='Z'?ch-'A'+10:ch>='a'&&ch<='z'?ch-'a'+10:ch=='.'?36:ch=='-'?37:ch=='+'?38:ch==':'?40:39;for(unsigned col=0;col<5;++col)for(unsigned row=0;row<7;++row)if(font[index][col]&(1<<row)){Canvas::IndexType i;i[0]=x+col;i[1]=y+row;RGB white;white.Fill(255);image->SetPixel(i,white);}x+=6;}}

// The historical view connects transformed B-spline lattice nodes, rather than
// displaying a regularly sampled image grid. Composite checkpoints contain the
// local spline alongside earlier maps; deliberately show that local lattice.
const mplus::BSplineTransform * FindSpline(const mplus::TransformType * t) {
 if (auto * b=dynamic_cast<const mplus::BSplineTransform *>(t)) return b;
 if (auto * c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t))
  for (int i=static_cast<int>(c->GetNumberOfTransforms())-1;i>=0;--i)
   if (auto * b=FindSpline(c->GetNthTransformConstPointer(i))) return b;
 return nullptr;
}
void DrawMeshLine(Canvas *canvas, double x0,double y0,double x1,double y1, unsigned panelX,unsigned panelY,unsigned panelW,unsigned panelH) {
 const auto sz=canvas->GetLargestPossibleRegion().GetSize();
 if(!std::isfinite(x0)||!std::isfinite(y0)||!std::isfinite(x1)||!std::isfinite(y1))return;
 // Bound traversal even for a pathological recorded transform.
 const double length=std::hypot(x1-x0,y1-y0);
 if(length>8.0*(sz[0]+sz[1]))return;
 const int steps=std::max(1,static_cast<int>(std::ceil(length*2)));
 for(int i=0;i<=steps;++i){const double t=double(i)/steps,x=x0+t*(x1-x0),y=y0+t*(y1-y0);
  const long ix=std::floor(x),iy=std::floor(y);
  for(int dy=0;dy<2;++dy)for(int dx=0;dx<2;++dx){const long px=ix+dx,py=iy+dy;
   if(px<static_cast<long>(panelX)||py<static_cast<long>(panelY)||px>=static_cast<long>(panelX+panelW)||py>=static_cast<long>(panelY+panelH))continue;
   const double alpha=0.85*(dx?x-ix:1-(x-ix))*(dy?y-iy:1-(y-iy));
   Canvas::IndexType q;q[0]=px;q[1]=py;auto c=canvas->GetPixel(q);
   c[0]=static_cast<unsigned char>(c[0]*(1-alpha));c[1]=static_cast<unsigned char>(c[1]*(1-alpha)+255*alpha);c[2]=static_cast<unsigned char>(c[2]*(1-alpha));canvas->SetPixel(q,c);
  }
 }
}

int main(int argc,char ** argv){try{
 if(argc<2||std::string(argv[1])=="--help"){std::cout<<"mplus-debug HISTORY_DIR --out FRAMES_DIR [--fixed FILE --moving FILE]\n  [--moving-labels FILE --fixed-labels FILE] [--direction forward|backward|all]\n  [--spacing-mm MM] [--orientation landscape|portrait] [--axis 0|1|2] [--slice-index INDEX] [--window LO HI] [--separate-windows] [--fixed-window LO HI --moving-window LO HI]\n  [--annotate] [--coefficient-heatmaps] [--roi-contours|--no-roi-panels] [--nifti] [--fields]\nROI comparison panels appear when labels are available. Fixed labels cyan/yellow, warped labels orange/green; same-label overlap white, different labels magenta.\nOriginal images are validated against recorded geometry and pixel fingerprints.\n";return argc<2?1:0;}
 const std::string directory=argv[1];std::map<std::string,std::string> options;bool nifti=false,fields=false,annotate=false,roiContours=true,roiRequested=false,coefficientHeatmaps=false;double low=NAN,high=NAN;bool separateWindows=false;std::map<std::string,std::pair<double,double>> explicitWindows;for(int i=2;i<argc;++i){std::string key=argv[i];if(key=="--coefficient-heatmaps")coefficientHeatmaps=true;else if(key=="--nifti")nifti=true;else if(key=="--fields")fields=true;else if(key=="--annotate")annotate=true;else if(key=="--roi-contours"){roiContours=true;roiRequested=true;}else if(key=="--no-roi-panels")roiContours=false;else if(key=="--separate-windows")separateWindows=true;else if(key=="--fixed-window"||key=="--moving-window"){if(i+2>=argc)throw std::invalid_argument(key+" needs two numbers");const double lo=std::stod(argv[++i]),hi=std::stod(argv[++i]);if(!std::isfinite(lo)||!std::isfinite(hi)||hi<=lo)throw std::invalid_argument("display window needs finite low < high");explicitWindows[key=="--fixed-window"?"fixed":"moving"]={lo,hi};}else if(key=="--window"){if(i+2>=argc)throw std::invalid_argument("--window needs two numbers");low=std::stod(argv[++i]);high=std::stod(argv[++i]);}else{if(i+1>=argc||key.rfind("--",0)!=0)throw std::invalid_argument("invalid mplus-debug option");options[key]=argv[++i];}}
 const std::set<std::string> known={"--out","--fixed","--moving","--moving-labels","--fixed-labels","--direction","--spacing-mm","--orientation","--axis","--slice-index"};for(const auto & item:options)if(!known.count(item.first))throw std::invalid_argument("unknown option: "+item.first);if(!options.count("--out"))throw std::invalid_argument("--out is required");const std::string out=options.at("--out");std::filesystem::create_directories(out);if(std::filesystem::exists(out+"/index.json"))throw std::invalid_argument("output already contains index.json; use a new output directory");
 mplus::HistoryJson history;std::ifstream in(directory+"/index.json");in>>history;if(history.at("schema")!="mplus.history.v1")throw std::invalid_argument("unsupported history schema");const auto direction=options.count("--direction")?options.at("--direction"):"forward";if(direction!="forward"&&direction!="backward"&&direction!="all")throw std::invalid_argument("invalid direction");const unsigned axis=options.count("--axis")?std::stoul(options.at("--axis")):2;if(axis>2)throw std::invalid_argument("axis must be 0..2");const double spacing=options.count("--spacing-mm")?std::stod(options.at("--spacing-mm")):history.at("render_defaults").at("spacing_mm").get<double>();if(!std::isfinite(spacing)||spacing<=0)throw std::invalid_argument("invalid spacing");const auto orientation=options.count("--orientation")?options.at("--orientation"):"landscape";if(orientation!="landscape"&&orientation!="portrait")throw std::invalid_argument("orientation must be landscape or portrait");
 std::map<std::string,Image::Pointer> images;for(const std::string key:{"fixed","moving"})images[key]=mplus::HistoryReadInput<Image>(directory,history.at("inputs"),key,options.count("--"+key)?options.at("--"+key):"");
 std::map<std::string,Labels::Pointer> labels;for(const auto & item:std::map<std::string,std::string>{{"fixed_labels","--fixed-labels"},{"moving_labels","--moving-labels"}})if(history.at("inputs").contains(item.first)){const auto & r=history.at("inputs").at(item.first);if(options.count(item.second)||r.contains("snapshot")||r.contains("path"))labels[item.first]=mplus::HistoryReadInput<Labels>(directory,history.at("inputs"),item.first,options.count(item.second)?options.at(item.second):"");}
 std::map<std::string,std::pair<double,double>> windows;for(const auto & pair:images){double lo=low,hi=high;if(!std::isfinite(lo)||!std::isfinite(hi)){lo=INFINITY;hi=-INFINITY;for(std::size_t i=0;i<pair.second->GetLargestPossibleRegion().GetNumberOfPixels();++i){double v=pair.second->GetBufferPointer()[i];if(std::isfinite(v)){lo=std::min(lo,v);hi=std::max(hi,v);}}}if(!std::isfinite(lo)||!std::isfinite(hi)||hi<lo)throw std::invalid_argument("invalid intensity window");windows[pair.first]=explicitWindows.count(pair.first)?explicitWindows.at(pair.first):std::make_pair(lo,std::max(hi,lo+1e-12));}
 mplus::HistoryJson index={{"schema","mplus.debug.render.v1"},{"source_history",std::filesystem::absolute(directory).string()},{"source_status",history.at("status")},{"layout","historical 1.3: fixed | registered; checkerboard | registered with green grid"},{"frames",mplus::HistoryJson::array()},{"warnings",mplus::HistoryJson::array()}};const auto start=std::chrono::steady_clock::now();
 mplus::HistoryAnalysis parameterAnalysis;
 std::set<std::string> contourWarnings;
 
 for(const auto & record:history.at("frames")){if(direction!="all"&&record.at("direction")!=direction)continue;if(!record.value("replayable",false)){index["warnings"].push_back("skipped missing state "+record.at("id").dump());continue;}const auto domain=history.at("domains").at(record.at("direction").get<std::string>());const auto fk=domain.at("fixed").get<std::string>(),mk=domain.at("moving").get<std::string>();auto fixed=images.at(fk),moving=images.at(mk);auto transform=mplus::ReplayHistoryCheckpoint(directory,record);parameterAnalysis.Observe(record,mplus::ReadTransform((std::filesystem::path(directory)/record.at("transform").get<std::string>()).string()),transform,fixed.GetPointer(),out,coefficientHeatmaps);
 auto reference=Image::New();auto size=fixed->GetLargestPossibleRegion().GetSize();auto h=fixed->GetSpacing();itk::ContinuousIndex<double,3> center;for(unsigned a=0;a<3;++a)center[a]=fixed->GetLargestPossibleRegion().GetIndex()[a];if(options.count("--slice-index")){std::size_t used=0;const auto & text=options.at("--slice-index");const long long index=std::stoll(text,&used);const auto first=fixed->GetLargestPossibleRegion().GetIndex()[axis];const auto last=first+static_cast<long long>(size[axis])-1;if(used!=text.size()||index<first||index>last)throw std::invalid_argument("slice-index outside reference image index range for "+record.at("direction").get<std::string>());center[axis]=index;}else center[axis]+=(size[axis]-1)/2.;mplus::PhysicalPoint origin;fixed->TransformContinuousIndexToPhysicalPoint(center,origin);for(unsigned a=0;a<3;++a){const double extent=(size[a]-1)*h[a];h[a]=spacing;size[a]=a==axis?1:std::size_t(std::floor(extent/spacing))+1;}reference->SetRegions(size);reference->SetOrigin(origin);reference->SetSpacing(h);reference->SetDirection(fixed->GetDirection());auto identity=itk::IdentityTransform<double,3>::New();auto f=mplus::WarpImage<Image>(fixed,identity,reference),m=mplus::WarpImage<Image>(moving,transform,reference);Labels::Pointer roi,fixedROI;const auto lk=domain.at("moving_labels").get<std::string>();const auto fixedLK=fk+"_labels";if(labels.count(lk))roi=mplus::WarpLabels(labels.at(lk).GetPointer(),transform,reference);if(roiContours&&labels.count(fixedLK))fixedROI=mplus::WarpLabels(labels.at(fixedLK).GetPointer(),identity,reference);if(roiContours&&roiRequested){for(const auto & labelKey:{fixedLK,lk})if(!labels.count(labelKey)&&contourWarnings.insert(labelKey).second){const std::string warning="ROI contour unavailable: "+labelKey+" was not recorded or supplied";index["warnings"].push_back(warning);std::cerr<<"mplus-debug: warning: "<<warning<<'\n';}}
 unsigned u=(axis+1)%3,v=(axis+2)%3;if(axis==1){u=0;v=2;}
 const unsigned width=size[u],height=size[v];
 // A constant physical margin keeps the animation dimensions stable across
 // linear and B-spline stages and exposes nodes outside the image boundary.
 const unsigned pad=std::min<unsigned>(std::ceil(30./spacing),std::min(width,height)/2);
 const unsigned panelW=width+2*pad,panelH=height+2*pad;
 const bool hasROI=roiContours&&(fixedROI||roi);
 const unsigned panelCount=hasROI?6:4,columns=orientation=="portrait"?2:(hasROI?3:2),rows=(panelCount+columns-1)/columns;
 if(hasROI)index["roi_overlay"]="Separate ROI-only and ROI-on-image panels: fixed label 1 cyan, 2 yellow; warped label 1 orange, 2 green; same-label overlap white; different-label overlap magenta.";
 index["orientation"]=orientation;index["layout"]=orientation=="portrait"?"two columns: fixed | registered; checkerboard | deformation"+(hasROI?std::string("; ROI comparison | ROI on registered image"):std::string()):hasROI?"three columns: fixed | registered | checkerboard; deformation | ROI comparison | ROI on registered image":"two columns: fixed | registered; checkerboard | deformation";
 auto canvas=Canvas::New();Canvas::SizeType cs;cs[0]=columns*panelW;cs[1]=rows*panelH;canvas->SetRegions(cs);canvas->Allocate();RGB black;black.Fill(0);canvas->FillBuffer(black);
 const auto window=windows.at(fk),movingWindow=separateWindows||explicitWindows.count(mk)?windows.at(mk):window;const auto gray=[&](double value){return static_cast<unsigned char>(255*std::clamp(std::isfinite(value)?(value-window.first)/(window.second-window.first):0.,0.,1.));};
 const auto edge=[&](const Labels * image,const Image::IndexType & q)->short {if(!image)return 0;const short label=image->GetPixel(q);if(label<=0)return 0;for(unsigned a:{u,v})for(int sign:{-1,1}){auto n=q;n[a]+=sign;if(n[a]<0||n[a]>=static_cast<long>(size[a])||image->GetPixel(n)!=label)return label;}return 0;};
 const auto spline=FindSpline(transform.GetPointer());
 const double gridMM=history.at("render_defaults").at("grid_mm");
 for(unsigned y=0;y<height;++y)for(unsigned x=0;x<width;++x){Image::IndexType q;q.Fill(0);q[u]=x;q[v]=y;const auto a=gray(f->GetPixel(q));const auto b=static_cast<unsigned char>(255*std::clamp(std::isfinite(m->GetPixel(q))?(m->GetPixel(q)-movingWindow.first)/(movingWindow.second-movingWindow.first):0.,0.,1.));
  double gridCoverage=0;
  if(!spline){mplus::PhysicalPoint world;reference->TransformIndexToPhysicalPoint(q,world);const auto mapped=transform->TransformPoint(world);const auto source=moving->TransformPhysicalPointToContinuousIndex<double>(mapped);
   auto wu=world,wv=world;for(unsigned k=0;k<3;++k){wu[k]+=reference->GetDirection()[k][u]*spacing;wv[k]+=reference->GetDirection()[k][v]*spacing;}
   const auto su=moving->TransformPhysicalPointToContinuousIndex<double>(transform->TransformPoint(wu));const auto sv=moving->TransformPhysicalPointToContinuousIndex<double>(transform->TransformPoint(wv));
   for(unsigned k:{u,v}){const double scale=moving->GetSpacing()[k],dist=std::abs(std::remainder(source[k]*scale,gridMM));const double footprint=std::max(1e-8,0.5*scale*(std::abs(su[k]-source[k])+std::abs(sv[k]-source[k])));gridCoverage=std::max(gridCoverage,std::clamp((0.35*spacing+footprint-dist)/(2*footprint),0.,1.));}}
  for(unsigned panel=0;panel<(hasROI?6u:4u);++panel){RGB color;color.Fill(panel==0?a:panel==2?(((x/8+y/8)%2)?a:b):panel==4?0:b);
   if(panel==3&&!spline)for(unsigned c=0;c<3;++c){const unsigned char green[3]={0,255,0};color[c]=static_cast<unsigned char>(color[c]*(1-gridCoverage)+green[c]*gridCoverage);}
   if(panel>=4){const short al=panel==4?(fixedROI?fixedROI->GetPixel(q):0):edge(fixedROI.GetPointer(),q);const short bl=panel==4?(roi?roi->GetPixel(q):0):edge(roi.GetPointer(),q);
    if(al>0||bl>0){const unsigned char fc[3][3]={{0,220,255},{255,220,0},{200,120,255}},mc[3][3]={{255,100,30},{60,240,70},{255,90,190}};const unsigned char *selected=al>0?fc[al==1?0:al==2?1:2]:mc[bl==1?0:bl==2?1:2];for(unsigned c=0;c<3;++c)color[c]=(al>0&&bl>0)?(al==bl?255:(c==1?0:255)):selected[c];}}
   Canvas::IndexType target;target[0]=pad+x+(panel%columns)*panelW;target[1]=pad+height-1-y+(panel/columns)*panelH;canvas->SetPixel(target,color);
  }
 }
 if(spline){
  auto coeff=spline->GetCoefficientImages()[0];const auto region=coeff->GetLargestPossibleRegion();const auto ns=region.GetSize();const auto first=region.GetIndex();
  struct Point {double x,y,z;};std::vector<Point> points(ns[0]*ns[1]*ns[2]);
  auto at=[&](unsigned i,unsigned j,unsigned k)->Point&{return points[(k*ns[1]+j)*ns[0]+i];};
  for(unsigned k=0;k<ns[2];++k)for(unsigned j=0;j<ns[1];++j)for(unsigned i=0;i<ns[0];++i){auto idx=first;idx[0]+=i;idx[1]+=j;idx[2]+=k;mplus::PhysicalPoint p;coeff->TransformIndexToPhysicalPoint(idx,p);const auto d=spline->TransformPoint(p);const auto ci=reference->TransformPhysicalPointToContinuousIndex<double>(d);at(i,j,k)={ci[u],ci[v],ci[axis]};}
  // Project a single nearest lattice plane: superimposing neighbouring
  // planes produces doubled lines that can be mistaken for folding.
  std::vector<double> planeSum(ns[axis],0.);std::vector<unsigned> planeCount(ns[axis],0);
  for(unsigned k=0;k<ns[2];++k)for(unsigned j=0;j<ns[1];++j)for(unsigned i=0;i<ns[0];++i){unsigned q[3]={i,j,k};const auto &p=at(i,j,k);if(std::isfinite(p.z)){planeSum[q[axis]]+=p.z;++planeCount[q[axis]];}}
  unsigned nearest=0;double distance=INFINITY;for(unsigned i=0;i<ns[axis];++i)if(planeCount[i]){const double d=std::abs(planeSum[i]/planeCount[i]);if(d<distance){distance=d;nearest=i;}}
  const unsigned deformationX=(3%columns)*panelW,deformationY=(3/columns)*panelH;
  auto line=[&](const Point &a,const Point &b){DrawMeshLine(canvas,deformationX+pad+a.x,deformationY+pad+height-1-a.y,deformationX+pad+b.x,deformationY+pad+height-1-b.y,deformationX,deformationY,panelW,panelH);};
  for(unsigned k=0;k<ns[2];++k)for(unsigned j=0;j<ns[1];++j)for(unsigned i=0;i<ns[0];++i){unsigned q[3]={i,j,k};if(q[axis]!=nearest)continue;for(unsigned dimension:{u,v})if(q[dimension]+1<ns[dimension]){auto n=std::array<unsigned,3>{i,j,k};++n[dimension];line(at(i,j,k),at(n[0],n[1],n[2]));}}
  // Dim yellow rectangle marks the image extent, as in the historical view.
  RGB border;border[0]=110;border[1]=110;border[2]=0;
  for(unsigned x=0;x<width;++x)for(unsigned yy:{0u,height-1}){Canvas::IndexType p;p[0]=deformationX+pad+x;p[1]=deformationY+pad+yy;canvas->SetPixel(p,border);}
  for(unsigned y=0;y<height;++y)for(unsigned xx:{0u,width-1}){Canvas::IndexType p;p[0]=deformationX+pad+xx;p[1]=deformationY+pad+y;canvas->SetPixel(p,border);}
 }
 const auto stem=record.at("stem").get<std::string>();mplus::WriteImage(out+"/"+stem+".png",canvas.GetPointer());auto frame=record;frame["png"]=stem+".png";frame["window"]={window.first,window.second};frame["moving_window"]={movingWindow.first,movingWindow.second};frame["slice_geometry"]=mplus::HistoryGeometry(reference);frame["panel_count"]=panelCount;frame["orientation"]=orientation;frame["deformation_view"]=spline?"local_bspline_control_lattice":"warped_regular_grid";frame["panel_padding_pixels"]=pad;if(annotate){std::ofstream text(out+"/"+stem+".txt");text<<"stage "<<record.at("stage_id")<<": "<<record.at("stage")<<" level "<<record.at("level")<<" event "<<record.at("event")<<" objective "<<record.at("objective")<<'\n';frame["annotation"]=stem+".txt";auto annotated=Canvas::New();const unsigned displayScale=std::max(1u,unsigned(std::ceil(256./cs[0])));auto sz=cs;sz[0]*=displayScale;sz[1]=sz[1]*displayScale+36;annotated->SetRegions(sz);annotated->Allocate();RGB black;black.Fill(0);annotated->FillBuffer(black);for(itk::ImageRegionConstIteratorWithIndex<Canvas> it(canvas,canvas->GetLargestPossibleRegion());!it.IsAtEnd();++it){auto original=it.GetIndex();for(unsigned dy=0;dy<displayScale;++dy)for(unsigned dx=0;dx<displayScale;++dx){auto q=original;q[0]=original[0]*displayScale+dx;q[1]=original[1]*displayScale+dy+36;annotated->SetPixel(q,it.Get());}}std::ostringstream title;title<<"STAGE "<<record.at("stage_id")<<" "<<record.at("stage").get<std::string>()<<" L "<<record.at("level")<<" "<<record.at("event").get<std::string>()<<" COST "<<record.at("objective");DrawHistoryText(annotated,title.str());mplus::WriteImage(out+"/"+stem+"_annotated.png",annotated.GetPointer());frame["annotated_png"]=stem+"_annotated.png";}
 if(nifti){auto warped=mplus::WarpImage<Image>(moving,transform,fixed);mplus::WriteImage(out+"/"+stem+"_warped.nii.gz",warped.GetPointer());if(labels.count(lk)){auto r=mplus::WarpLabels(labels.at(lk).GetPointer(),transform,fixed);mplus::WriteImage(out+"/"+stem+"_labels.nii.gz",r.GetPointer());}}
 if(fields){auto displacement=mplus::DisplacementField(transform,fixed);mplus::WriteImage(out+"/"+stem+"_displacement.nii.gz",displacement.GetPointer());auto jacobian=mplus::JacobianDeterminants(transform,fixed);mplus::WriteImage(out+"/"+stem+"_jacobian.nii.gz",jacobian.GetPointer());}index["frames"].push_back(frame);
 }
 if(index["frames"].empty()){const std::string warning="no replayable frames for requested direction";index["warnings"].push_back(warning);std::cerr<<"mplus-debug: warning: "<<warning<<'\n';}
 index["render_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();parameterAnalysis.Finish(out,history);index["parameter_analysis"]={{"json","parameter_analysis.json"},{"csv","trajectory.csv"},{"plots","trajectory.svg"}};std::ofstream output(out+"/index.json.tmp");output<<index.dump(2)<<'\n';output.close();std::filesystem::rename(out+"/index.json.tmp",out+"/index.json");std::cout<<index["frames"].size()<<" offline PNG frames; "<<index["render_seconds"]<<" render seconds\n";return 0;
 }catch(const std::exception & e){std::cerr<<"mplus-debug: "<<e.what()<<'\n';return 1;}}
