#pragma once
#include "mplus/Config.h"

namespace mplus {
// Editor guidance is generated from native serialization. The resolver remains
// authoritative for optional fields, unknown keys and contextual compatibility.
inline Json SchemaForExample(const Json & value) {
  Json schema=Json::object();
  if(value.is_object()){
    schema["type"]="object";schema["properties"]=Json::object();
    for(auto i=value.begin();i!=value.end();++i)schema["properties"][i.key()]=SchemaForExample(i.value());
  }else if(value.is_array()){
    schema["type"]="array";if(!value.empty())schema["items"]=SchemaForExample(value.front());
  }else if(value.is_boolean())schema["type"]="boolean";
  else if(value.is_number_integer())schema["type"]="integer";
  else if(value.is_number())schema["type"]="number";
  else if(value.is_string())schema["type"]="string";
  schema["default"]=value;return schema;
}
inline Json ConfigurationSchema() {
  auto configuration=ParseConfig(Json::object());auto schema=SchemaForExample(ConfigJson(configuration));
  schema["$schema"]="https://json-schema.org/draft/2020-12/schema";
  schema["title"]="Mplus configuration editor guidance";
  schema["description"]="Generated native types/defaults and capability choices. Run mplus config for complete contextual validation; this schema alone does not establish support.";
  schema["x-capabilities"]=CapabilitiesJson();schema["x-stage-defaults"]=Json::object();
  Json choices=Json::array();
  for(const auto kind:TransformCapabilities()){
    const auto stage=StageJson(DefaultStage(kind));schema["x-stage-defaults"][ToString(kind)]=stage;
    auto choice=SchemaForExample(stage);choice.erase("default");choice["required"]={"transform"};choice["properties"]["transform"]={{"const",ToString(kind)}};
    choice["properties"]["metric"]["properties"]["derivative_mode"]["enum"]={"weighted_sum","normalized_direction"};
    Json optimizers=Json::array();for(const auto & optimizer:OptimizerCapabilities())if((kind==TransformKind::BSpline||kind==TransformKind::SVF)?optimizer.nonrigid:optimizer.linear)if(optimizer.name!="versor_rigid"||kind==TransformKind::Rigid)optimizers.push_back(optimizer.name);
    choice["properties"]["optimizer"]["properties"]["type"]["enum"]=optimizers;choices.push_back(choice);
  }
  schema["properties"]["stages"]["items"]={{"anyOf",choices}};
  schema["properties"]["backward_stages"]={{"type","array"},{"items",{{"anyOf",choices}}}};
  schema["properties"]["backend"]["enum"]=CapabilitiesJson()["strategies"]["backend"];
  schema["properties"]["preset"]["enum"]=PresetNames();return schema;
}
}
