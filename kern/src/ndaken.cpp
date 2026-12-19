// Gekruiste daken: gemeenschappelijk deel van twee extrusies van een symmetrische boog, als NURBS-schil.
#include "nurbs.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {
using Veelhoek=std::vector<P>;
constexpr double eps=1e-10;

// Snij een convexe veelhoek met n.p >= h. Een hoek op de snijlijn
// blijft één hoek, ook als daar twee randlijnen samenvallen.
Veelhoek knip(const Veelhoek& v,P n,double h) {
    Veelhoek r;
    for (std::size_t i=0;i<v.size();++i) {
        P p=v[i],q=v[(i+1)%v.size()];
        double a=dot(p,n)-h,b=dot(q,n)-h;
        if (a>=-eps) r.push_back(p);
        if ((a>eps && b<-eps) || (a<-eps && b>eps)) r.push_back(p+(q-p)*(a/(a-b)));
    }
    return r;
}

// Knip het homogene stuurpolygoon van een rationale Bezierkromme op [a,b].
Kromme stuk(Kromme k,double a,double b) {
    if (b<a) return keer(stuk(k,b,a));
    eis(a<b,"leeg parameterinterval in de dakrand");
    auto meng=[&](int i,int j,double t) {
        double s=(1-t)*k.w[i],r=t*k.w[j];
        k.p[i]=(k.p[i]*s+k.p[j]*r)/(s+r);
        k.w[i]=s+r;
    };
    for (int n=k.g;n>0;--n) for (int i=0;i<n;++i) meng(i,i+1,a);
    for (int n=1;n<=k.g;++n) for (int i=k.g;i>=n;--i) meng(i,i-1,(1-b)/(1-a));
    return k;
}

// Profiel in de y,z-richting, uitgestrekt langs x. Symmetrie en
// monotoniciteit maken de hoogte strikt dalend met de afstand tot de
// x-as. De boog hoeft geen cirkel te zijn en de voet geen vierkant.
Kromme profiel(const Lap& l,double bodem) {
    eis(l.gu==1 && l.p.size()==2 && l.p.front().size()==std::size_t(l.gv+1),
        "gekruiste daken vragen een recht uitgestrekte Bezierboog");
    auto k=rand(l,1);
    double a=l.p[0][0].x,b=l.p[1][0].x;
    eis(a<0 && b>0 && k.p.front().z>bodem,"draaias niet binnen de voet of profiel onder de vloer");
    for (int j=0;j<=k.g;++j) {
        P p=k.p[j],q=k.p[k.g-j];
        eis(p.x==b && l.p[0][j]==P{a,p.y,p.z} && l.w[0][j]==k.w[j],
            "dak is geen translatie van een profiel langs x");
        eis(p.y==-q.y && p.z==q.z && k.w[j]==k.w[k.g-j] && (!j || p.y>k.p[j-1].y),
            "profiel niet symmetrisch of niet enkelwaardig langs y");
    }
    // Met positieve gewichten volstaat een dalend stuurpolygoon op
    // de tweede helft. Aan de top is de eerste raaklijn horizontaal.
    auto helft=stuk(k,.5,1);
    eis(helft.p.front().z>helft.p.back().z+eps,"vlak profiel zonder eenduidige snijlijn");
    for (int i=1;i<=helft.g;++i)
        eis(helft.p[i].z<=helft.p[i-1].z+1e-13,"profiel niet bewezen dalend vanaf de as");
    return k;
}

// Til een rechte grens in het grondvlak op de uitgestrekte boog.
// Behalve op een beschrijvende is de plaats langs de grens affien in
// de dwarscoördinaat van het profiel. De gewichten blijven dus geldig.
Kromme til(const Kromme& k,P y,P a,P b) {
    auto parameter=[&](double d) {
        eis(d>=k.p.front().y-eps && d<=k.p.back().y+eps,"grondlijn buiten de dakboog");
        double s=0,t=1;
        for (int i=0;i<55;++i) {
            double m=(s+t)*.5;
            if (k(m).y<d) s=m;
            else t=m;
        }
        return (s+t)*.5;
    };
    double u=dot(y,a),v=dot(y,b);
    if (std::abs(v-u)<eps) {
        P h{0,0,k(parameter(u)).z};
        return lijn(a+h,b+h);
    }
    auto r=stuk(k,parameter(u),parameter(v));
    for (P& p:r.p) p=a+(b-a)*((p.y-u)/(v-u))+P{0,0,p.z};
    return r;
}

// De niet gepaarde randen van de bovenkant begrenzen de opgaande
// wanden. Ook bij scheve kruising moet er één gesloten omtrek zijn.
void sluit_zijden(Lichaam& b,Lus buiten,double bodem) {
    eis(buiten.size()>=3,"geen gesloten dakomtrek");
    auto voet=[&](P p){return P{p.x,p.y,bodem};};
    Lus vloer;
    P begin=buiten.front().p.front(),huidig=begin;
    while (!buiten.empty()) {
        auto i=std::find_if(buiten.begin(),buiten.end(),[&](const Kromme& k) {
            return norm(k.p.front()-huidig)<eps;
        });
        eis(i!=buiten.end(),"onderbroken dakomtrek");
        P q=i->p.back(),u=voet(huidig),v=voet(q);
        vloer.push_back(lijn(u,v));
        b.vlak({vloer.back(),lijn(v,q),keer(*i),lijn(huidig,u)});
        huidig=q;
        buiten.erase(i);
    }
    eis(norm(huidig-begin)<eps,"open dakomtrek");
    b.vlak(keer(vloer));
}
}

// Gemeenschappelijk deel van twee op dezelfde hoogte geplaatste
// extrusies van een symmetrische boog. Het laagste dak is dat met
// de grootste absolute dwarscoördinaat. De scheidingslijnen volgen
// dus uit de twee richtingen, onafhankelijk van de boogvorm.
void kruis_daken(Lichaam& b,const Lap& eerste,double graden,double bodem) {
    eerste.toets();
    auto k=profiel(eerste,bodem);
    double t=graden*pi/180,cs=wis::cos(t),sn=wis::sin(t);
    eis(std::abs(sn)>1e-8,"parallelle of bijna parallelle dakassen");
    const P x[]={{1,0,0},{cs,sn,0}},y[]={{0,1,0},{-sn,cs,0}};
    double a=eerste.p[0][0].x,c=eerste.p[1][0].x,h=k.p.back().y;
    Veelhoek voet{{a,-h,0},{c,-h,0},{c,h,0},{a,h,0}};
    voet=knip(voet,x[1],a);
    voet=knip(voet,x[1]*(-1),-c);
    for (int s:{-1,1}) voet=knip(voet,y[1]*s,-h);
    Lus buiten;
    for (int i:{0,1}) {
        auto l=eerste;
        for (auto& rij:l.p) for (P& p:rij) p=x[i]*p.x+y[i]*p.y+P{0,0,p.z};
        for (int s:{-1,1}) {
            auto deel=knip(voet,y[i]*s-y[1-i],0);
            deel=knip(deel,y[i]*s+y[1-i],0);
            eis(deel.size()>=3,"ontaarde daksector");
            Lus r;
            for (std::size_t j=0;j<deel.size();++j) {
                P p=deel[j],q=deel[(j+1)%deel.size()];
                r.push_back(til(k,y[i],p,q));
                auto zelfde=std::find_if(buiten.begin(),buiten.end(),[&](const Kromme& e) {
                    return norm(e.p.back()-r.back().p.front())<eps && norm(e.p.front()-r.back().p.back())<eps;
                });
                if (zelfde!=buiten.end()) buiten.erase(zelfde);
                else buiten.push_back(r.back());
            }
            b.trim(l,r);
        }
    }
    sluit_zijden(b,buiten,bodem);
}
} // namespace wkern::nurbs
