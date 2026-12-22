#pragma once
#include <stdexcept>
#include <string>
namespace mplus
{
// Numeric values are legacy aliases, never the preferred serialized interface.
enum class DerivativeComposition { WeightedSum=0, NormalizedDirection=1, LegacyReferenceBalance=2 };
inline const char * Name(DerivativeComposition mode)
{
 switch(mode){case DerivativeComposition::WeightedSum:return "weighted_sum";case DerivativeComposition::NormalizedDirection:return "normalized_direction";case DerivativeComposition::LegacyReferenceBalance:return "legacy_reference_balance";}
 throw std::invalid_argument("unknown derivative composition");
}
inline DerivativeComposition ParseDerivativeComposition(const std::string & name)
{
 if(name=="weighted_sum"||name=="consistent")return DerivativeComposition::WeightedSum;
 if(name=="normalized_direction")return DerivativeComposition::NormalizedDirection;
 if(name=="legacy_reference_balance")return DerivativeComposition::LegacyReferenceBalance;
 throw std::invalid_argument("derivative_mode: expected weighted_sum, normalized_direction or legacy_reference_balance");
}
}
