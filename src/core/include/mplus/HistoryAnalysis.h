#pragma once
#include "mplus/Convergence.h"
#include "mplus/BSplineInit.h"
#include "itkRGBPixel.h"
#include <fstream>
#include <iomanip>
namespace mplus {
// Standalone renderer analysis only. Never instantiated by registration.
class HistoryAnalysis {
 struct Prior {std::string layout;std::vector<double> coefficients;};
 std::map<std::string,Prior> previous;
 std::map<std::string,std::vector<PhysicalPoint>> probes,lastPoints;
 HistoryJson rows=HistoryJson::array();std::map<std::string,unsigned> savedSequence;
 static std::string XML(std::string value){std::string out;for(char c:value){if(c=='&')out+="&amp;";else if(c=='<')out+="&lt;";else if(c=='>')out+="&gt;";else if(c=='\"')out+="&quot;";else out+=c;}return out;}
 void Parts(const TransformType * transform,const std::string & path,const std::string & direction,const TransformType * velocityLeaf,const std::string & directory,const std::string & stem,bool heatmaps,HistoryJson & components){
  if(const auto * composite=dynamic_cast<const itk::CompositeTransform<double,3> *>(transform)){
   for(unsigned i=0;i<composite->GetNumberOfTransforms();++i)Parts(composite->GetNthTransformConstPointer(i),path+"_"+std::to_string(i),direction,velocityLeaf,directory,stem,heatmaps,components);return;
  }
  HistoryJson component={{"part",path},{"type",transform->GetTransformTypeAsString()}};
  if(const auto * linear=dynamic_cast<const LinearTransform *>(transform)){
   const auto matrix=linear->GetMatrix();vnl_svd<double> svd(matrix.GetVnlMatrix().as_matrix());const auto rotation=svd.U()*svd.V().transpose();
   const auto stretch=rotation.transpose()*matrix.GetVnlMatrix();double trace=0;for(unsigned a=0;a<3;++a)trace+=rotation[a][a];
   const double determinant=vnl_det(matrix.GetVnlMatrix());const bool proper=determinant>0&&svd.sigma_min()>1e-10;
   component["decomposition"]="right polar A=R*S; diagonal stretch and off-diagonal symmetric shear; rotation unavailable for reflection/degeneracy";
   component["reflection_or_degenerate"]=!proper;component["determinant"]=determinant;
   component["rotation_degrees"]=proper?HistoryJson(std::acos(std::clamp((trace-1)/2,-1.,1.))*180/std::acos(-1.)):HistoryJson(nullptr);
   double norm=0;for(unsigned a=0;a<3;++a){component["translation_mm"].push_back(linear->GetTranslation()[a]);component["stretch_diagonal"].push_back(stretch[a][a]);norm+=std::pow(linear->GetTranslation()[a],2);for(unsigned b=0;b<3;++b){component["matrix"].push_back(matrix[a][b]);component["symmetric_stretch"].push_back(stretch[a][b]);}}
   component["translation_norm_mm"]=std::sqrt(norm);
  }
  if(const auto * spline=dynamic_cast<const BSplineTransform *>(transform)){
   const bool velocity=transform==velocityLeaf;
   const auto & p=spline->GetParameters();const std::size_t n=p.Size()/3;const auto & fixed=spline->GetFixedParameters();
   const auto layout=std::string(velocity?"velocity:":"displacement:")+HistoryHash(fixed.data_block(),fixed.Size()*sizeof(double));
   const auto key=direction+"|"+path;const auto before=previous.find(key);
   const bool compatible=before!=previous.end()&&before->second.layout==layout&&before->second.coefficients.size()==p.Size();
   double sum=0,maximum=0,deltaSum=0,deltaMax=0;
   std::vector<double> heat(n);
   for(std::size_t i=0;i<n;++i){double value=0,delta=0;for(unsigned a=0;a<3;++a){value+=p[a*n+i]*p[a*n+i];if(compatible)delta+=std::pow(p[a*n+i]-before->second.coefficients[a*n+i],2);}
    sum+=value;maximum=std::max(maximum,std::sqrt(value));deltaSum+=delta;deltaMax=std::max(deltaMax,std::sqrt(delta));heat[i]=std::sqrt(compatible?delta:value);
   }
   component["representation"]=velocity?"velocity_coefficients_mm_per_unit_time":"B-spline_displacement_coefficients_mm";
   component["coefficient_vector_rms"]=n?std::sqrt(sum/n):0;component["coefficient_vector_max"]=maximum;
   component["compatible_previous_lattice"]=compatible;component["coefficient_change_rms"]=compatible&&n?HistoryJson(std::sqrt(deltaSum/n)):HistoryJson(nullptr);component["coefficient_change_max"]=compatible?HistoryJson(deltaMax):HistoryJson(nullptr);
   component["lattice_geometry"]=HistoryGeometry(spline->GetCoefficientImages()[0]);
   if(heatmaps&&n){using Pixel=itk::RGBPixel<unsigned char>;using Canvas=itk::Image<Pixel,2>;auto image=Canvas::New();const auto size=spline->GetCoefficientImages()[0]->GetLargestPossibleRegion().GetSize();Canvas::SizeType area;area[0]=size[0];area[1]=size[1];image->SetRegions(area);image->Allocate();const double scale=std::max(1e-12,compatible?deltaMax:maximum);
    for(unsigned y=0;y<size[1];++y)for(unsigned x=0;x<size[0];++x){const double value=std::clamp(heat[x+size[0]*(y+size[1]*(size[2]/2))]/scale,0.,1.);Pixel color;color[0]=255*value;color[1]=128*(1-value);color[2]=255*(1-value);Canvas::IndexType index;index[0]=x;index[1]=y;image->SetPixel(index,color);}
    const auto file=stem+path+"_coefficients.png";WriteImage(directory+"/"+file,image.GetPointer());component["heatmap"]=file;component["heatmap_max"]=scale;component["heatmap_semantics"]="middle lattice-index z plane; coefficient vector change when compatible, otherwise magnitude; not physical flow";
   }
   previous[key]={layout,std::vector<double>(p.begin(),p.end())};
  }
  components.push_back(component);
 }
public:
 template<class Image> void Observe(const HistoryJson & record,const TransformType * native,const TransformType * physical,const Image * reference,const std::string & directory,bool heatmaps){
  const auto direction=record.at("direction").template get<std::string>();if(!probes.count(direction))probes[direction]=ConvergenceProbes(reference,64);
  auto points=MapConvergenceProbes(physical,probes.at(direction));double squared=0;const bool known=lastPoints.count(direction)&&lastPoints.at(direction).size()==points.size();
  if(known)for(unsigned i=0;i<points.size();++i)squared+=points[i].SquaredEuclideanDistanceTo(lastPoints.at(direction)[i]);lastPoints[direction]=points;
  HistoryJson row={{"direction",direction},{"stage",record.at("stage")},{"stage_id",record.at("stage_id")},{"level",record.at("level")},{"event",record.at("event")},{"seconds",record.value("seconds",HistoryJson(nullptr))},{"capture_sequence",record.value("capture_sequence",record.at("id"))},{"direction_sequence",record.value("direction_sequence",HistoryJson(savedSequence[direction]++))},{"objective",record.value("objective",HistoryJson(nullptr))},{"common_probe_motion_rms_mm",known?HistoryJson(std::sqrt(squared/points.size())):HistoryJson(nullptr)},{"components",HistoryJson::array()},{"cached",record.value("metadata",HistoryJson::object())}};
  vnl_matrix<double> design(points.size(),4),mapped(points.size(),3);for(unsigned i=0;i<points.size();++i){for(unsigned a=0;a<3;++a){design[i][a]=probes.at(direction)[i][a];mapped[i][a]=points[i][a];}design[i][3]=1;}
  const auto residual=mapped-design*vnl_svd<double>(design).solve(mapped);row["nonaffine_probe_residual_rms_mm"]=residual.fro_norm()/std::sqrt(double(points.size()));
  row["nonaffine_probe_scope"]="least-squares affine residual on 64 common physical sites; not anatomical utility or a global topology guarantee";
  const bool velocity=row["cached"].value("representation",std::string())=="svf_velocity";
  const TransformType * velocityLeaf=velocity?native:nullptr;
  while(const auto * composite=dynamic_cast<const itk::CompositeTransform<double,3> *>(velocityLeaf)){if(!composite->GetNumberOfTransforms()){velocityLeaf=nullptr;break;}velocityLeaf=composite->GetNthTransformConstPointer(composite->GetNumberOfTransforms()-1);}
  Parts(native,"part",direction,velocityLeaf,directory,record.at("stem").template get<std::string>(),heatmaps,row["components"]);
  rows.push_back(row);
 }
 void Finish(const std::string & directory,const HistoryJson & history){
  HistoryJson document={{"schema","mplus.history.analysis.v1"},{"scope","offline native parameters and common fixed-domain physical probes; no objective/gradient evaluations"},{"motion_probes_per_direction",64},{"gaps",history.value("gaps",HistoryJson::array())},{"asynchronous",history.value("asynchronous",HistoryJson::object())},{"records",rows}};
  {std::ofstream out(directory+"/parameter_analysis.json");out<<document.dump(2)<<'\n';}
  {std::ofstream out(directory+"/trajectory.csv");out<<"direction,stage_id,level,seconds,capture_sequence,event,objective,physical_motion_rms_mm\n";for(const auto & row:rows){out<<row["direction"].dump()<<','<<row["stage_id"]<<','<<row["level"]<<',';for(const auto * key:{"seconds","capture_sequence","event","objective","common_probe_motion_rms_mm"}){if(!row[key].is_null())out<<row[key];if(std::string(key)!="common_probe_motion_rms_mm")out<<',';}out<<'\n';}}
  std::ofstream svg(directory+"/trajectory.svg");svg<<"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1000\" height=\"1460\" viewBox=\"0 0 1000 1460\"><rect width=\"1000\" height=\"1460\" fill=\"white\"/><text x=\"30\" y=\"24\" font-family=\"sans-serif\" font-size=\"15\">Saved cadence only. Separate axes; gaps break lines. Coefficients are not physical flow.</text>";
  const std::vector<std::pair<std::string,std::string>> panels={{"common_probe_motion_rms_mm","Composed map motion (mm)"},{"objective","Available cached objective"},{"translation_norm_mm","Native translation norm (mm)"},{"rotation_degrees","Polar rotation (degrees)"},{"displacement_change_rms","Compatible B-spline coefficient change (mm)"},{"velocity_change_rms","Compatible SVF velocity coefficient change (mm / time)"},{"scaled_gradient_l2","Cached scaled gradient L2"},{"step_cosine","Cached physical step cosine"},{"objective_relative_range","Cached relative objective range"},{"scale","Polar diagonal stretch mean (unitless)"}};
  unsigned panel=0;for(const auto & item:panels){const double ox=50+(panel%2)*500,oy=70+(panel/2)*280;const auto value=[&](const HistoryJson & row)->double{
    if((item.first=="scaled_gradient_l2"||item.first=="step_cosine"||item.first=="objective_relative_range")&&row["cached"].contains("convergence")){const auto & q=row["cached"]["convergence"];return q.contains(item.first)&&q[item.first].is_number()?q[item.first].get<double>():NAN;}
    if(item.first=="displacement_change_rms"||item.first=="velocity_change_rms"){for(auto it=row["components"].rbegin();it!=row["components"].rend();++it){const auto & c=*it;if(c.contains("representation")&&(c["representation"]=="velocity_coefficients_mm_per_unit_time")== (item.first=="velocity_change_rms")&&c["coefficient_change_rms"].is_number())return c["coefficient_change_rms"].get<double>();}return NAN;}
    if(row.contains(item.first))return row[item.first].is_number()?row[item.first].get<double>():NAN;
    for(auto it=row["components"].rbegin();it!=row["components"].rend();++it){const auto & component=*it;if(item.first=="scale"&&component.contains("stretch_diagonal")){double sum=0;for(const auto & v:component["stretch_diagonal"])sum+=v.get<double>()/3.;return sum;}if(component.contains(item.first)&&component[item.first].is_number())return component[item.first].get<double>();}return NAN;};
   double tmax=0,lo=0,hi=0;for(const auto & row:rows){const double v=value(row);if(row["seconds"].is_number())tmax=std::max(tmax,row["seconds"].get<double>());if(std::isfinite(v)){lo=std::min(lo,v);hi=std::max(hi,v);}}
   if(hi-lo<1e-12)hi=lo+1;tmax=std::max(tmax,1e-9);
   svg<<"<text x=\""<<ox<<"\" y=\""<<oy-15<<"\" font-size=\"12\" font-family=\"sans-serif\">"<<XML(item.second)<<"</text><path d=\"M"<<ox<<' '<<oy<<" V"<<oy+200<<" H"<<ox+410<<"\" fill=\"none\" stroke=\"#888\"/>";
   for(const std::string direction:{"forward","backward"}){bool connected=false;unsigned previousSequence=0;svg<<"<path d=\"";for(const auto & row:rows){if(row["direction"]!=direction)continue;const double v=value(row);const unsigned seq=row["direction_sequence"].get<unsigned>();if(!std::isfinite(v)||!row["seconds"].is_number()){connected=false;continue;}const bool gap=connected&&seq!=previousSequence+1;svg<<(connected&&!gap?" L":" M")<<ox+410*row["seconds"].get<double>()/tmax<<' '<<oy+200-200*(v-lo)/(hi-lo);connected=true;previousSequence=seq;}svg<<"\" fill=\"none\" stroke=\""<<(direction=="forward"?"#006b8f":"#a84800")<<"\" stroke-width=\"1.5\"/>";}
   svg<<"<text x=\""<<ox<<"\" y=\""<<oy+220<<"\" font-size=\"10\">0 – "<<tmax<<" seconds; y "<<lo<<" – "<<hi<<"; blue forward / orange backward</text>";++panel;
  }svg<<"</svg>\n";
 }
};
}
