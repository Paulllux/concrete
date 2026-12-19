#pragma once
// Receptlezer: gevallen en recepten uit een receptbank.

#include "../src/kern.h"

#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace wkern {

namespace bew { struct Op; }
namespace veeg { struct Recept; }
using BewRecept=std::function<std::vector<bew::Op>()>;
using VeegRecept=std::shared_ptr<const veeg::Recept>;

struct Geval {
    std::string naam, groep, exact, fout;
    std::optional<double> ref;
    bool ondersteund = true;
    std::vector<Bewerking> ops;
};

std::vector<Geval> lees_bank(std::string_view json, bool fase5 = false);
// Selectie zonder toegang tot de referentievelden.
using Recept=std::function<std::vector<Bewerking>()>;
Recept zoek_recept(std::string_view json,std::string_view naam,BewRecept* extra=nullptr,
                   VeegRecept* veegop=nullptr);
// De algemene vormen hebben eigen bewerkingen en een andere referentietoets.
std::vector<Geval> lees_proefbank(std::string_view json);
std::string citeer(std::string_view tekst);

}
