#include <array>
#include "mplus/Registration.h"
#include "mplus/SVFMath.h"
#include "core_phantom.h"
#include <iostream>
// The same native transform through its general ITK interface forces the retained
// dense fallback, providing an independent traversal/accumulation reference.
class DenseReference : public mplus::TransformType {
public:
 using Self=DenseReference;using Superclass=mplus::TransformType;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
 mplus::TransformType::Pointer backend;
 void Configure(mplus::TransformType * t){backend=t;SetParameters(t->GetParameters());SetFixedParameters(t->GetFixedParameters());}
 void SetParameters(const ParametersType & p) override {this->m_Parameters=p;backend->SetParameters(p);}
 void SetFixedParameters(const FixedParametersType & p) override {this->m_FixedParameters=p;backend->SetFixedParameters(p);}
 NumberOfParametersType GetNumberOfParameters() const override {return backend->GetNumberOfParameters();}
 OutputPointType TransformPoint(const InputPointType & x) const override {return backend->TransformPoint(x);}
 void ComputeJacobianWithRespectToParameters(const InputPointType & x,JacobianType & j) const override {backend->ComputeJacobianWithRespectToParameters(x,j);}
};
void Require(bool x,const char * why){if(!x)throw std::runtime_error(why);}
int main(){try{
 itk::Matrix<double,3,3> direction;direction.SetIdentity();direction[0][0]=direction[1][1]=std::cos(.13);direction[0][1]=-std::sin(.13);direction[1][0]=std::sin(.13);auto image=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity,direction);auto labels=phantom::Sample<phantom::LabelType>(16,2,[](auto p){return p;},phantom::Label,direction);auto spacing=image->GetSpacing();spacing[0]=1.7;spacing[1]=2.3;image->SetSpacing(spacing);labels->SetSpacing(spacing);
 auto spline=mplus::MakeBSplineTransform(image.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=spline->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.13+.02*std::sin(.31*i);spline->SetParameters(p);
 mplus::FlowGrid grid;grid.geometry=mplus::DoubleField::New();itk::Size<3> size;size.Fill(8);grid.geometry->SetRegions(size);grid.geometry->SetOrigin(image->GetOrigin());grid.geometry->SetDirection(direction);auto h=spacing;for(unsigned i=0;i<3;++i)h[i]*=15./7;grid.geometry->SetSpacing(h);auto upstream=itk::AffineTransform<double,3>::New();upstream->SetIdentity();upstream->Rotate3D(itk::Vector<double,3>(std::array<double,3>{{0,0,1}}),.03);auto dense=mplus::DenseFlowTransform::New();dense->Configure(grid,upstream);auto field=dense->GetParameters();for(unsigned i=0;i<field.Size();++i)field[i]=.17+.02*std::sin(.73*i);dense->SetParameters(field);
 const auto evaluate=[&](mplus::TransformType * t,bool reference){auto wrapper=DenseReference::New();wrapper->Configure(t);mplus::MetricSettings settings;settings.mi={0,0,0};settings.label.kappa=settings.label.kappaDerivative=1;settings.label.sampling=.125;settings.consistentSpatialDerivatives=true;settings.threads=1;auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();mplus::ConfigureMetric(metric.GetPointer(),settings,4096,image->GetSpacing());mplus::ConfigureLabelMetric(metric.GetPointer(),settings.label,4096,labels.GetPointer(),labels.GetPointer());metric->SetFixedImage(image);metric->SetMovingImage(image);metric->SetFixedImageRegion(image->GetBufferedRegion());metric->SetTransform(reference?wrapper.GetPointer():t);metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());metric->Initialize();double value;itk::Array<double> gradient;auto parameters=t->GetParameters();metric->GetValueAndDerivative(parameters,value,gradient);
 if(!reference){double analytic=0;auto plus=parameters,minus=parameters;for(unsigned i=0;i<parameters.Size();++i){const double d=std::cos(.61*i);analytic+=gradient[i]*d;plus[i]+=1e-5*d;minus[i]-=1e-5*d;}const double error=std::abs((metric->GetValue(plus)-metric->GetValue(minus))/2e-5-analytic);std::cout<<"nonzero sparse label FD "<<error<<'\n';Require(error<1e-8,"sparse label derivative");}t->SetParameters(parameters);return std::make_pair(value,gradient);};
 for(auto * t:std::vector<mplus::TransformType *>{spline.GetPointer(),dense.GetPointer()}){auto a=evaluate(t,false),b=evaluate(t,true);double error=0;for(unsigned i=0;i<a.second.Size();++i)error=std::max(error,std::abs(a.second[i]-b.second[i]));std::cout<<t->GetNameOfClass()<<" dense/sparse value "<<std::abs(a.first-b.first)<<" gradient "<<error<<'\n';Require(std::abs(a.first-b.first)<1e-12&&error<1e-12,"dense/sparse disagreement");}
 // The shared B-spline traversal also serves physical image losses.
 mplus::PhysicalMetricSettings setting;setting.kind="huber";setting.weight=setting.derivative=1;setting.sampling=.125;mplus::PhysicalMetric<phantom::ImageType> loss;loss.Initialize(image,image,setting);spline->SetParameters(p);itk::Array<double> g(p.Size());g.Fill(0);loss.Evaluate(spline,&g);auto plus=p,minus=p;double analytic=0;for(unsigned i=0;i<p.Size();++i){const double d=std::cos(.73*i);analytic+=g[i]*d;plus[i]+=1e-5*d;minus[i]-=1e-5*d;}spline->SetParameters(plus);const auto a=loss.Evaluate(spline);spline->SetParameters(minus);const auto b=loss.Evaluate(spline);const auto error=std::abs((a-b)/2e-5-analytic);Require(error<1e-7,"shared physical support derivative");std::cout<<"shared Huber support FD "<<error<<" sparse traversal PASS\n";return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
