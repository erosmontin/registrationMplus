#include "../3DRegistration/MetricsConfig.h"
#include <map>
#include <cassert>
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
    assert(c.mi.weight==1 && c.ngf.derivative==.5);
    vm["modality"].value="singlemodal";
    vm["mattespercentage"]={".01",false};
    c=MetricsConfig::Resolve(vm);
    assert(c.mi.weight==0 && c.mse.weight==1 && c.mi.samplingPercent==.01);
    vm["alpha"]={"0.3",false};
    c=MetricsConfig::Resolve(vm);
    assert(c.mi.derivative==.3);
    vm["alphaderivative"]={"0",false};
    assert(MetricsConfig::Resolve(vm).mi.derivative==0);
}
