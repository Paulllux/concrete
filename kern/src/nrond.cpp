// Kwadrieken herkennen op rationale lappen, en het gemeenschappelijke deel van ronde lappen.
#include "nurbs.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {
// Een kwadriek herkennen op een rationele lap. Na vermenigvuldiging
// met het kwadraat van de noemer moet elke Bernsteincoëfficiënt van
// |P-C|²-r² verdwijnen. Bij een cilinder valt de z-term weg.
double binom(int n,int k) {
    double b=1;
    for (int i=1;i<=k;++i) b=b*(n+1-i)/i;
    return b;
}
void toets_rond(const Lap& l,P c,double r,bool bol) {
    const int m=l.gu,n=l.gv;
    eis(r>0 && m<=6 && n<=6,"ongeldige straal of te hoge graad voor kwadriekherkenning");
    std::vector<Rij> som(2*m+1,Rij(2*n+1)),gewicht=som;
    auto d=[&](int i,int j) {
        auto p=l.p[i][j]-c;
        if (!bol) p.z=0;
        return p;
    };
    for (int i=0;i<=m;++i) for (int j=0;j<=n;++j)
        for (int a=0;a<=m;++a) for (int b=0;b<=n;++b) {
            double w=l.w[i][j]*l.w[a][b]*binom(m,i)*binom(m,a)*binom(n,j)*binom(n,b);
            som[i+a][j+b]+=w*(dot(d(i,j),d(a,b))-r*r);
            gewicht[i+a][j+b]+=w;
        }
    for (int i=0;i<=2*m;++i) for (int j=0;j<=2*n;++j)
        eis(std::abs(som[i][j])<=1e-10*r*gewicht[i][j],"NURBS wijkt af van de ronde drager");
}

// Isoleer een Béziervak aan weerszijden van volledig ingevoegde knopen.
// Herparametriseren naar [0,1] wijzigt de polen en gewichten niet.
Lap vak(const Lap& l,int u,int v) {
    auto knopen=[](const Rij& k,int i,int g) {
        eis(k.at(i+1)==k.at(i+g) && k.at(i+g+1)==k.at(i+2*g) && k[i+g]<k[i+g+1],
            "onvolledig ingevoegde knoop tussen ronde vakken");
        Rij r(g+1,0); r.resize(2*g+2,1); return r;
    };
    Lap s{l.gu,l.gv,knopen(l.ku,u,l.gu),knopen(l.kv,v,l.gv),{},{}};
    for (int i=u;i<=u+l.gu;++i) {
        s.p.emplace_back(l.p[i].begin()+v,l.p[i].begin()+v+l.gv+1);
        s.w.emplace_back(l.w[i].begin()+v,l.w[i].begin()+v+l.gv+1);
    }
    return s;
}
Kromme boog(P c,P a,P b) {
    const P x=a-c,y=b-c;
    const double w=norm(x+y)/(2*norm(x));
    eis(w>1e-6 && std::abs(norm(x)-norm(y))<1e-9,"ongeldige korte cirkelboog");
    return bezier({a,c+(x+y)/ (2*w*w),b},{1,w,1});
}
void toets_vakken(const Lap& l) {
    l.toets();
    eis((l.p.size()-1)%l.gu==0 && (l.p.front().size()-1)%l.gv==0,
        "rondloop vraagt Bezier-vakken");
}
}

// Gemeenschappelijk deel van twee congruente, rondlopende lappen.
// De verschuiving volgt een equatoriale as van het polennet. De
// middelloodlijn in de meridiaan levert het vlak van de snijcirkel.
// De beide oppervlakken blijven delen van de ingevoerde splines.
void snij_ronde_lappen(Lichaam& g,const Lap& l,P d) {
    toets_vakken(l);
    const auto& rij=l.p.front();
    const P c=(rij.front()+rij.back())/2;
    const double r=norm(rij.back()-c),h=norm(d)/2;
    eis(h>0 && h<r && d.z==0,"geen dwarse snijcirkel van verschoven ronde lappen");
    const P x=d/(2*h),z{0,0,1},y=kruis(z,x);
    const double rho=std::sqrt((r-h)*(r+h));
    const P midden=c+d/2;
    for (int i=0;i<int(l.p.size())-1;i+=l.gu)
        for (int j=0;j<int(rij.size())-1;j+=l.gv) {
            auto s=vak(l,i,j);
            toets_rond(s,c,r,true);
            P p=s(.5,.5).p-c;
            int sx=dot(p,x)>0?1:-1,sy=dot(p,y)>0?1:-1,sz=dot(p,z)>0?1:-1;
            // Eén kwadrant van de evenaar en één van de meridiaan
            // per vak. De drie hoekpunten bepalen samen de octant.
            auto hoek=[&](P doel) {
                for (int a:{0,s.gu}) for (int b:{0,s.gv})
                    if (norm(s.p[a][b]-doel)<1e-9) return true;
                return false;
            };
            eis(hoek(c+x*(sx*r)) && hoek(c+y*(sy*r)) && hoek(c+z*(sz*r)),
                "verplaatsing ligt niet langs een kwadrantgrens van het rondlopende vlak");
            const P as=sx>0?c:c+d;
            if (sx<0) for (auto& regel:s.p) for (auto& q:regel) q=q+d;
            const P a=as+x*(sx*r),b=midden+y*(sy*rho),e=midden+z*(sz*rho);
            Lus grens{boog(as,a,b),boog(midden,b,e),boog(as,e,a)};
            if (sx*sy*sz<0) grens=keer(grens);
            auto jet=s(.5,.5);
            g.trim(s,grens,{},dot(kruis(jet.du,jet.dv),jet.p-as)<0);
        }
}

namespace {
Lus cirkel(P c,double r) {
    P x{r,0,0},y{0,r,0};
    Lus l;
    for (int i=0;i<4;++i) {
        l.push_back(boog(c,c+x,c+y));
        P p=x;
        x=y; y=p*(-1);
    }
    return l;
}
// Uitwendige mantel van één hoogte-interval, inclusief de overgang
// vanaf de voorgaande straal. Een sprong geeft een vlakke ring.
void band(Lichaam& g,P c,double r,double eind,double vorig) {
    auto onder=cirkel(c,r),boven=cirkel({c.x,c.y,eind},r);
    if (!vorig) g.vlak(keer(onder));
    else if (vorig<r) g.vlak(keer(onder),{cirkel(c,vorig)});
    else if (vorig>r) g.vlak(cirkel(c,vorig),{keer(onder)});
    for (std::size_t i=0;i<onder.size();++i) {
        auto& a=onder[i]; auto& b=boven[i];
        g.cilinder(c,{0,0,1},r,{a,lijn(a.p.back(),b.p.back()),keer(b),lijn(b.p.front(),a.p.front())});
    }
}
}

// Vereniging van een cilinder met een coaxiaal ringvolume. Toets
// zowel de drager als de volle omloop en het hele hoogte-interval van
// de binnenmantel vóór het weglaten van het gedeelde grensdeel.
void verenig_coaxiaal(Lichaam& g,P basis,double r,double top,const Lap& binnen,
                       P buiten,double R,double eind) {
    toets_vakken(binnen);
    eis(basis.x==buiten.x && basis.y==buiten.y && basis.z<=buiten.z &&
        buiten.z<eind && eind<=top && R>r && binnen.gv==1 && binnen.p.front().size()==2,
        "de ring moet coaxiaal en binnen de hoogte van de cilinder liggen");
    double draaihoek=0;
    for (int i=0;i<int(binnen.p.size())-1;i+=binnen.gu) {
        auto s=vak(binnen,i,0);
        toets_rond(s,basis,r,false);
        for (int j=0;j<=s.gu;++j) {
            auto p=s.p[j][0],q=s.p[j][1];
            eis(p.z==buiten.z && q.z==eind && p.x==q.x && p.y==q.y &&
                s.w[j][0]==s.w[j][1],"binnenmantel heeft geen passende beschrijvenden");
            if (j) {
                P a=s.p[j-1][0]-buiten,b=p-buiten;
                double hoek=wis::atan2(kruis(a,b).z,dot(a,b));
                eis(hoek>0 && hoek<pi,"geen stijgende omloop van de binnenmantel");
                draaihoek+=hoek;
            }
        }
    }
    eis(std::abs(draaihoek-2*pi)<1e-12 && norm(binnen.p.front()[0]-binnen.p.back()[0])<1e-10,
        "binnenmantel moet precies eenmaal rondlopen");
    if (basis.z<buiten.z) band(g,basis,r,buiten.z,0);
    band(g,buiten,R,eind,basis.z<buiten.z?r:0);
    if (eind<top) band(g,{basis.x,basis.y,eind},r,top,R);
    g.vlak(cirkel({basis.x,basis.y,top},eind<top?r:R));
}
}
