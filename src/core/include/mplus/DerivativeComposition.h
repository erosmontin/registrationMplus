#pragma once
#include <stdexcept>
#include <string>
namespace mplus {
enum class DerivativeComposition { WeightedSum, NormalizedDirection };
inline const char * Name(DerivativeComposition mode){switch(mode){case DerivativeComposition::WeightedSum:return "weighted_sum";case DerivativeComposition::NormalizedDirection:return "normalized_direction";}throw std::invalid_argument("unknown derivative composition");}
inline DerivativeComposition ParseDerivativeComposition(const std::string & name){if(name=="weighted_sum")return DerivativeComposition::WeightedSum;if(name=="normalized_direction")return DerivativeComposition::NormalizedDirection;throw std::invalid_argument("derivative_mode: expected weighted_sum or normalized_direction; numeric/reference aliases removed");}
}
