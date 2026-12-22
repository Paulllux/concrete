#pragma once
// Recipe reader: cases and recipes from a recipe bank.

#include "core/types.h"

#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace wkern {

namespace feat { struct Op; }
namespace sweep { struct Recipe; }
using FeatRecipe=std::function<std::vector<feat::Op>()>;
using SweepRecipe=std::shared_ptr<const sweep::Recipe>;

struct Case {
    std::string name, group, exact, error;
    std::optional<double> ref;
    bool supported = true;
    std::vector<Operation> ops;
};

std::vector<Case> read_bank(std::string_view json, bool phase5 = false);
// Selection without access to the reference fields.
using Recipe=std::function<std::vector<Operation>()>;
Recipe find_recipe(std::string_view json,std::string_view name,FeatRecipe* extra=nullptr,
                   SweepRecipe* sweep_op=nullptr);
// The general shapes have their own operations and another reference check.
std::vector<Case> read_test_bank(std::string_view json);
std::string quote(std::string_view text);

}
