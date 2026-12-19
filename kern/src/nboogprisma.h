#pragma once
// Prisma op een boogomtrek als gerichte NURBS-schil.
#include "nurbs.h"
#include "draairand.h"
#include <optional>

namespace wkern::nurbs {
// Gerichte schil van een (gelost) prisma op een boogomtrek; leeg bij een kroon.
std::optional<Lichaam> boogprisma(const draairand::BoogPrismaVorm&);
}
