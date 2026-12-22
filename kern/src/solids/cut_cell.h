#pragma once
// Cut cell: closed bounds in the local cut chart.
#include "solids/cut_chart.h"

namespace wkern::freeform::boundary {

// Closed bounds in the local cut chart. Only strictly separated intervals may exclude each other, also for
// exactly touching surfaces.
struct CutCell {
    using I=algebra::filter::Interval;
    static constexpr double inf=algebra::filter::infinite;
    double low[3]={-inf,-inf,-inf},high[3]={inf,inf,inf};
    static I range(S x) {
        using namespace algebra::filter;
        const auto e=upper(abs(x.m)+abs(x.l)+x.e);
        if (!std::isfinite(e) || !std::isfinite(x.h)) return {-inf,inf};
        return {down(x.h-e),op(x.h+e)};
    }
    bool empty() const {
        return low[0]>high[0] || low[1]>high[1] || low[2]>high[2];
    }
    bool loose(const CutCell& b) const {
        for (int k=0;k<3;++k) if (low[k]>b.high[k] || high[k]<b.low[k]) return true;
        return false;
    }
    void cut(const CutCell& b) {
        for (int k=0;k<3;++k) {
            low[k]=std::max(low[k],b.low[k]);
            high[k]=std::min(high[k],b.high[k]);
        }
    }
    void append(const CutCell& b) {
        if (b.empty()) return;
        if (empty()) { *this=b; return; }
        for (int k=0;k<3;++k) {
            low[k]=std::min(low[k],b.low[k]);
            high[k]=std::max(high[k],b.high[k]);
        }
    }
    void line(const Chart& t) {
        using namespace algebra::filter;
        // The line has unit denominator. Solve the two cut conditions for each coordinate and intersect the
        // parameter intervals.
        I u(-1,1);
        for (int k=0;k<3;++k) {
            auto d=range(t.p[k].c[1]);
            if (!d.sign()) continue;
            auto x=(I(low[k],high[k])-range(t.p[k].c[0]))*I(down(1/d.h),op(1/d.l));
            u.l=std::max(u.l,x.l); u.h=std::min(u.h,x.h);
            if (u.l>u.h) { low[0]=inf; high[0]=-inf; return; }
        }
        for (int k=0;k<3;++k) {
            auto x=range(t.p[k].c[0])+u*range(t.p[k].c[1]);
            low[k]=std::max(low[k],x.l);
            high[k]=std::min(high[k],x.h);
        }
    }
};

inline std::vector<CutCell> cut_cells(const Model& m) {
    using namespace algebra::filter;
    std::vector<CutCell> cell(m.d.size());
    CutCell result;
    for (auto& o:m.ops) {
        CutCell group;
        for (Id j=o.begin;j<o.end;) {
            auto& d=m.d[j];
            CutCell shape;
            if (d.shape==Shape::box) {
                // The two free sides of each face span its whole rectangle. The first corner holds the fixed
                // coordinate.
                for (int k=0;k<3;++k) {
                    Interval step[3]={Interval(0),Interval(0),Interval(0)};
                    for (int l=0;l<3;++l) {
                        auto x=CutCell::range(m.d[j+2*l+1].p[k])-CutCell::range(d.p[k]);
                        step[l]={std::min(x.l,0.),std::max(x.h,0.)};
                    }
                    for (int l=0;l<6;++l) {
                        auto x=CutCell::range(m.d[j+l].p[k])+step[(l/2+1)%3]+step[(l/2+2)%3];
                        cell[j+l].low[k]=x.l;
                        cell[j+l].high[k]=x.h;
                    }
                }
                shape=cell[j];
                shape.append(cell[j+1]);
                j+=6;
            } else if (d.shape==Shape::sphere) {
                for (int k=0;k<3;++k) {
                    auto x=CutCell::range(d.p[k])+Interval(-d.r.norm(),d.r.norm());
                    shape.low[k]=x.l; shape.high[k]=x.h;
                }
                cell[j++]=shape;
            } else {
                // The lateral lies in the convex hull of the caps. The radius projection in k is r |w × e_k|,
                // bounded by r times the sum of the other absolute axis components.
                for (Id l:{j+1,j+2}) {
                    const auto& p=m.d[l].p;
                    auto r=(d.r+d.k*in(d.w,p-d.p)).norm();
                    for (int k=0;k<3;++k) {
                        double radius=op(r*std::min(1.,op(d.w[(k+1)%3].norm()+d.w[(k+2)%3].norm())));
                        auto x=CutCell::range(p[k])+Interval(-radius,radius);
                        cell[l].low[k]=x.l; cell[l].high[k]=x.h;
                    }
                }
                shape=cell[j+1];
                shape.append(cell[j+2]);
                cell[j]=shape;
                j+=3;
            }
            group.cut(shape);
        }
        for (Id j=o.begin;j<o.end;++j) cell[j].cut(group);
        if (o.kind==OpKind::base) result=group;
        if (o.kind==OpKind::plus) result.append(group);
        if (o.kind==OpKind::cut) result.cut(group);
    }
    for (Id j=0;j<m.d.size();++j) {
        cell[j].cut(result);
        if (m.source[j]!=j) cell[m.source[j]].append(cell[j]);
    }
    return cell;
}
}
