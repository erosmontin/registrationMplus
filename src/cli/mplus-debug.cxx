// Offline playback only. No registration or optimizer is invoked here.
#include "mplus/HistoryReplay.h"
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

int main(int argc,char ** argv){try{
 if(argc<2||std::string(argv[1])=="--help"){std::cout<<"mplus-debug HISTORY_DIR --out FRAMES_DIR [--fixed FILE --moving FILE]\n  [--moving-labels FILE --fixed-labels FILE] [--direction forward|backward|all]\n  [--spacing-mm MM] [--axis 0|1|2] [--window LO HI] [--annotate] [--nifti] [--fields]\nOriginal images are validated against recorded geometry and pixel fingerprints.\n";return argc<2?1:0;}
 const std::string directory=argv[1];std::map<std::string,std::string> options;bool nifti=false,fields=false,annotate=false;double low=NAN,high=NAN;for(int i=2;i<argc;++i){std::string key=argv[i];if(key=="--nifti")nifti=true;else if(key=="--fields")fields=true;else if(key=="--annotate")annotate=true;else if(key=="--window"){if(i+2>=argc)throw std::invalid_argument("--window needs two numbers");low=std::stod(argv[++i]);high=std::stod(argv[++i]);}else{if(i+1>=argc||key.rfind("--",0)!=0)throw std::invalid_argument("invalid mplus-debug option");options[key]=argv[++i];}}
 const std::set<std::string> known={"--out","--fixed","--moving","--moving-labels","--fixed-labels","--direction","--spacing-mm","--axis"};for(const auto & item:options)if(!known.count(item.first))throw std::invalid_argument("unknown option: "+item.first);if(!options.count("--out"))throw std::invalid_argument("--out is required");const std::string out=options.at("--out");std::filesystem::create_directories(out);if(std::filesystem::exists(out+"/index.json"))throw std::invalid_argument("output already contains index.json; use a new output directory");
 mplus::HistoryJson history;std::ifstream in(directory+"/index.json");in>>history;if(history.at("schema")!="mplus.history.v1")throw std::invalid_argument("unsupported history schema");const auto direction=options.count("--direction")?options.at("--direction"):"forward";if(direction!="forward"&&direction!="backward"&&direction!="all")throw std::invalid_argument("invalid direction");const unsigned axis=options.count("--axis")?std::stoul(options.at("--axis")):2;if(axis>2)throw std::invalid_argument("axis must be 0..2");const double spacing=options.count("--spacing-mm")?std::stod(options.at("--spacing-mm")):history.at("render_defaults").at("spacing_mm").get<double>();if(!std::isfinite(spacing)||spacing<=0)throw std::invalid_argument("invalid spacing");
 std::map<std::string,Image::Pointer> images;for(const std::string key:{"fixed","moving"})images[key]=mplus::HistoryReadInput<Image>(directory,history.at("inputs"),key,options.count("--"+key)?options.at("--"+key):"");
 std::map<std::string,Labels::Pointer> labels;for(const auto & item:std::map<std::string,std::string>{{"fixed_labels","--fixed-labels"},{"moving_labels","--moving-labels"}})if(history.at("inputs").contains(item.first)){const auto & r=history.at("inputs").at(item.first);if(options.count(item.second)||r.contains("snapshot")||r.contains("path"))labels[item.first]=mplus::HistoryReadInput<Labels>(directory,history.at("inputs"),item.first,options.count(item.second)?options.at(item.second):"");}
 std::map<std::string,std::pair<double,double>> windows;for(const auto & pair:images){double lo=low,hi=high;if(!std::isfinite(lo)||!std::isfinite(hi)){lo=INFINITY;hi=-INFINITY;for(std::size_t i=0;i<pair.second->GetLargestPossibleRegion().GetNumberOfPixels();++i){double v=pair.second->GetBufferPointer()[i];if(std::isfinite(v)){lo=std::min(lo,v);hi=std::max(hi,v);}}}if(!std::isfinite(lo)||!std::isfinite(hi)||hi<lo)throw std::invalid_argument("invalid intensity window");windows[pair.first]={lo,std::max(hi,lo+1e-12)};}
 mplus::HistoryJson index={{"schema","mplus.debug.render.v1"},{"source_history",std::filesystem::absolute(directory).string()},{"source_status",history.at("status")},{"layout","historical 1.3: fixed | registered; checkerboard | registered with green grid"},{"frames",mplus::HistoryJson::array()},{"warnings",mplus::HistoryJson::array()}};const auto start=std::chrono::steady_clock::now();
 for(const auto & record:history.at("frames")){if(direction!="all"&&record.at("direction")!=direction)continue;if(!record.value("replayable",false)){index["warnings"].push_back("skipped missing state "+record.at("id").dump());continue;}const auto domain=history.at("domains").at(record.at("direction").get<std::string>());const auto fk=domain.at("fixed").get<std::string>(),mk=domain.at("moving").get<std::string>();auto fixed=images.at(fk),moving=images.at(mk);auto transform=mplus::ReplayHistoryCheckpoint(directory,record);
 auto reference=Image::New();auto size=fixed->GetLargestPossibleRegion().GetSize();auto h=fixed->GetSpacing();itk::ContinuousIndex<double,3> center;for(unsigned a=0;a<3;++a)center[a]=fixed->GetLargestPossibleRegion().GetIndex()[a];center[axis]+=(size[axis]-1)/2.;mplus::PhysicalPoint origin;fixed->TransformContinuousIndexToPhysicalPoint(center,origin);for(unsigned a=0;a<3;++a){const double extent=(size[a]-1)*h[a];h[a]=spacing;size[a]=a==axis?1:std::size_t(std::floor(extent/spacing))+1;}reference->SetRegions(size);reference->SetOrigin(origin);reference->SetSpacing(h);reference->SetDirection(fixed->GetDirection());auto identity=itk::IdentityTransform<double,3>::New();auto f=mplus::WarpImage<Image>(fixed,identity,reference),m=mplus::WarpImage<Image>(moving,transform,reference);Labels::Pointer roi;const auto lk=domain.at("moving_labels").get<std::string>();if(labels.count(lk))roi=mplus::WarpLabels(labels.at(lk).GetPointer(),transform,reference);
 unsigned u=(axis+1)%3,v=(axis+2)%3;if(axis==1){u=0;v=2;}const unsigned width=size[u],height=size[v];auto canvas=Canvas::New();Canvas::SizeType cs;cs[0]=2*width;cs[1]=2*height;canvas->SetRegions(cs);canvas->Allocate();const auto window=windows.at(fk);const auto gray=[&](double value){return static_cast<unsigned char>(255*std::clamp(std::isfinite(value)?(value-window.first)/(window.second-window.first):0.,0.,1.));};
 for(unsigned y=0;y<height;++y)for(unsigned x=0;x<width;++x){Image::IndexType q;q.Fill(0);q[u]=x;q[v]=y;const auto a=gray(f->GetPixel(q)),b=gray(m->GetPixel(q));mplus::PhysicalPoint world;reference->TransformIndexToPhysicalPoint(q,world);const auto mapped=transform->TransformPoint(world);const auto source=moving->TransformPhysicalPointToContinuousIndex<double>(mapped);bool grid=false;const double gridMM=history.at("render_defaults").at("grid_mm");for(unsigned k:{u,v})grid=grid||std::abs(std::remainder(source[k]*moving->GetSpacing()[k],gridMM))<=.3*spacing;
 for(unsigned panel=0;panel<4;++panel){RGB color;color.Fill(panel==0?a:panel==2?(((x/8+y/8)%2)?a:b):b);if(panel==3&&grid){color[0]=40;color[1]=220;color[2]=80;}if((panel==1||panel==3)&&roi&&roi->GetPixel(q)>0){const auto label=roi->GetPixel(q);const unsigned char bone[2][3]={{240,80,60},{80,150,250}};for(unsigned c=0;c<3;++c)color[c]=.6*color[c]+.4*bone[label==2][c];}Canvas::IndexType target;target[0]=x+(panel%2)*width;target[1]=height-1-y+(panel/2)*height;canvas->SetPixel(target,color);}}
 const auto stem=record.at("stem").get<std::string>();mplus::WriteImage(out+"/"+stem+".bmp",canvas.GetPointer());auto frame=record;frame["bmp"]=stem+".bmp";frame["window"]={window.first,window.second};frame["slice_geometry"]=mplus::HistoryGeometry(reference);if(annotate){std::ofstream text(out+"/"+stem+".txt");text<<"stage "<<record.at("stage_id")<<": "<<record.at("stage")<<" level "<<record.at("level")<<" event "<<record.at("event")<<" objective "<<record.at("objective")<<'\n';frame["annotation"]=stem+".txt";auto annotated=Canvas::New();const unsigned displayScale=std::max(1u,unsigned(std::ceil(256./cs[0])));auto sz=cs;sz[0]*=displayScale;sz[1]=sz[1]*displayScale+36;annotated->SetRegions(sz);annotated->Allocate();RGB black;black.Fill(0);annotated->FillBuffer(black);for(itk::ImageRegionConstIteratorWithIndex<Canvas> it(canvas,canvas->GetLargestPossibleRegion());!it.IsAtEnd();++it){auto original=it.GetIndex();for(unsigned dy=0;dy<displayScale;++dy)for(unsigned dx=0;dx<displayScale;++dx){auto q=original;q[0]=original[0]*displayScale+dx;q[1]=original[1]*displayScale+dy+36;annotated->SetPixel(q,it.Get());}}std::ostringstream title;title<<"STAGE "<<record.at("stage_id")<<" "<<record.at("stage").get<std::string>()<<" L "<<record.at("level")<<" "<<record.at("event").get<std::string>()<<" COST "<<record.at("objective");DrawHistoryText(annotated,title.str());mplus::WriteImage(out+"/"+stem+"_annotated.bmp",annotated.GetPointer());frame["annotated_bmp"]=stem+"_annotated.bmp";}
 if(nifti){auto warped=mplus::WarpImage<Image>(moving,transform,fixed);mplus::WriteImage(out+"/"+stem+"_warped.nii.gz",warped.GetPointer());if(labels.count(lk)){auto r=mplus::WarpLabels(labels.at(lk).GetPointer(),transform,fixed);mplus::WriteImage(out+"/"+stem+"_labels.nii.gz",r.GetPointer());}}
 if(fields){auto displacement=mplus::DisplacementField(transform,fixed);mplus::WriteImage(out+"/"+stem+"_displacement.nii.gz",displacement.GetPointer());auto jacobian=mplus::JacobianDeterminants(transform,fixed);mplus::WriteImage(out+"/"+stem+"_jacobian.nii.gz",jacobian.GetPointer());}index["frames"].push_back(frame);
 }
 index["render_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();std::ofstream output(out+"/index.json.tmp");output<<index.dump(2)<<'\n';output.close();std::filesystem::rename(out+"/index.json.tmp",out+"/index.json");std::cout<<index["frames"].size()<<" offline BMP frames; "<<index["render_seconds"]<<" render seconds\n";return 0;
 }catch(const std::exception & e){std::cerr<<"mplus-debug: "<<e.what()<<'\n';return 1;}}
