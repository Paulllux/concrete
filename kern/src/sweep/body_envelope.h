#pragma once
// The solid that a body with free faces sweeps: the complex of its sheets, strips and caps, without what certainly lies inside, bounded
// to a shell by body_sweep::limit.
#include "sweep/body_cover.h"
#include "sweep/trim.h"

namespace wkern::body_sweep {
class BodyEnvelope {
public:
    BodyEnvelope(const nurbs::Solid& body,const BodyMotion& motion);
    // The pieces that may lie on the boundary of the swept solid, with the test that decides.
    Bounding candidates() const;
    // The bounded solid, closed and oriented. Whether it is the swept one is for check() in envelope_check.h.
    Shell shell() const;
    const ContactComplex& complex() const { return *complex_; }
    const BodyCover& cover() const { return *cover_; }
    const std::vector<ContactPatch>& patches() const { return *patches_; }
    double size() const { return size_; }              // of the swept solid
    // The depth, as a share of that size, from which on a point counts as inside: the distance is exact but for the patches of the solid
    // (6e-11 of the size).
    static constexpr double inside=1e-8;
private:
    BodyMotion motion_;
    std::unique_ptr<const ContactBody> body_;
    std::unique_ptr<const ContactComplex> complex_;
    std::shared_ptr<const BodyCover> cover_;
    std::shared_ptr<const std::vector<ContactPatch>> patches_;
    double size_=0,fine_=0;                            // of the swept solid; the finest cell of the cover
};
}
