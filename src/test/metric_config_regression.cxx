#include "../3DRegistration/MetricsConfig.h"
#include <map>
#include <stdexcept>
void require(bool condition) {
    if (!condition) throw std::runtime_error("Metric configuration regression");
}
struct Option {
    std::string value;
    bool implicit=true;
    bool defaulted()const{return implicit;}
    template<class T> T as()const;
};
template<> std::string Option::as<std::string>() const{return value;}
template<> double Option::as<double>() const{return std::stod(value);}
struct Options:std::map<std::string,Option>{
    using std::map<std::string,Option>::operator[];
    const Option& operator[](std::string key)const{return at(key);}
};
int main(){
    Options vm;
    for(auto key:{"alpha","lambda","nu","rho","yota","sigma"}){
        vm[key].value="0";
        vm[std::string(key)+"derivative"].value="0";
    }
    for(auto key:{"preset","metrics","metric-derivatives","metric-sampling","mattespercentage","ngfpercentage","msepercentage","gdpercentage","ncpercentage","nmipercentage"}) vm[key].value="";
    vm["alpha"].value="1"; vm["lambda"].value=".5"; vm["modality"].value="custom";
    auto c=MetricsConfig::Resolve(vm);
    require(c.mi.weight==1 && c.ngf.derivative==.5);
    vm["modality"].value="singlemodal";
    vm["mattespercentage"]={".01",false};
    c=MetricsConfig::Resolve(vm);
    require(c.mi.weight==0 && c.mse.weight==1 && c.mi.samplingPercent==.01);
    vm["alpha"]={"0.3",false};
    c=MetricsConfig::Resolve(vm);
    require(c.mi.derivative==.3);
    vm["alphaderivative"]={"0",false};
    require(MetricsConfig::Resolve(vm).mi.derivative==0);

    for (auto& option : vm) option.second.implicit=true;
    vm["metrics"].value="1,1e-5,0,0,0,1e-5";
    vm["metric-derivatives"].value=vm["metrics"].value;
    vm["metric-sampling"].value="0.3,0.3,0,0,0,0.3";
    c=MetricsConfig::Resolve(vm);
    require(c.mse.samplingPercent==0 && c.mi.samplingPercent==.3);
    const char* samples[]={"mattespercentage","ngfpercentage","msepercentage",
                           "gdpercentage","ncpercentage","nmipercentage"};
    for (unsigned i=0;i<6;++i) {
        for (auto weights : {"0,0,0,0,0,0", "1,1,1,1,1,1"}) {
            vm["metrics"].value=weights;
            for (auto derivatives : {"0,0,0,0,0,0", "1,1,1,1,1,1"}) {
                vm["metric-derivatives"].value=derivatives;
                vm["metric-sampling"].value="1,1,1,1,1,1";
                const bool disabled=weights[0]=='0' && derivatives[0]=='0';
                for (auto fraction : {"0", "-0.1", "1.1", "nan", "inf", "0.1", "1"}) {
                    vm[samples[i]]={fraction,false};
                    bool rejected=false;
                    try { MetricsConfig::Resolve(vm); }
                    catch (const std::invalid_argument&) { rejected=true; }
                    const std::string f=fraction;
                    const bool valid=f=="0.1" || f=="1" || (f=="0" && disabled);
                    require(rejected!=valid);
                }
                vm[samples[i]].implicit=true;
            }
        }
    }
}
