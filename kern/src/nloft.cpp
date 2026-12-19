// Lofts en vegen langs gidsen als NURBS: regelwanden, spiralen en rationale normaalstelsels.
#include "nurbs.h"
#include <complex>
#include "wis.h"

namespace wkern::nurbs {
namespace {
using Punten=std::vector<P>;

Lus veelhoek(const Punten& p) {
    Lus l;
    for (std::size_t i=0;i<p.size();++i) l.push_back(lijn(p[i],p[(i+1)%p.size()]));
    return l;
}

Punten rechthoek(P a) {
    return {{-a.x,-a.y,a.z},{a.x,-a.y,a.z},{a.x,a.y,a.z},{-a.x,a.y,a.z}};
}

// Elke gids volgt één hoek van de doorsnede. De parameter langs alle
// gidsen is dezelfde. Gelijke gewichten geven rechte dwarsverbindingen.
void regelwanden(Lichaam& b,const std::vector<Kromme>& gids) {
    Punten begin,eind;
    for (std::size_t i=0;i<gids.size();++i) {
        const auto& g=gids[i];
        begin.push_back(g.p.front());
        eind.push_back(g.p.back());
        b.voeg(regel(gids[(i+1)%gids.size()],g));
    }
    b.vlak(keer(veelhoek(begin)));
    if (!std::all_of(eind.begin(),eind.end(),[&](P x){return x==eind.front();}))
        b.vlak(veelhoek(eind));
}

// Bewijs positieve halve breedten uit de Bernstein-coëfficiënten.
// Alleen de laatste doorsnede mag tot een punt inkrimpen.
bool positief(Rij a,int diepte) {
    if (a.front()<=0 || a.back()<0) return false;
    if (*std::min_element(a.begin(),a.end())>=0) return true;
    if (!diepte) return false;
    Rij links{a.front()};
    for (std::size_t n=a.size()-1;n;n--) {
        for (std::size_t j=0;j<n;++j) a[j]=(a[j]+a[j+1])/2;
        links.push_back(a.front());
    }
    return positief(a,diepte-1) && positief(links,diepte-1);
}

void spiegelgids(Lichaam& b,const Rij& xyz) {
    eis(xyz.size()%3==0 && xyz.size()>=6 && xyz.size()<=48,"verwacht een Beziergids van graad 1 tot 15");
    std::array<Punten,4> hoeken;
    Rij x,y;
    for (std::size_t i=0;i<xyz.size();i+=3) {
        eis(!i || xyz[i+2]>xyz[i-1],"stijging van de loftgids niet bewezen");
        x.push_back(xyz[i]);
        y.push_back(xyz[i+1]);
        const auto p=rechthoek({x.back(),y.back(),xyz[i+2]});
        for (int j=0;j<4;++j) hoeken[j].push_back(p[j]);
    }
    eis((x.back()==0)==(y.back()==0) && positief(x,14) && positief(y,14),
        "de loft vereist positieve breedten tot aan een eventuele spits");
    std::vector<Kromme> gids;
    for (const auto& p:hoeken) gids.push_back(bezier(p));
    regelwanden(b,gids);
}

// Op elk deel van de spiraal de draaiing exp(i*x) rond het midden
// benaderen. Bij |x| <= pi/6 is het restant na graad 11 begrensd door
// (pi/6)^12/12! < 1e-12. Horner in Bernsteinvorm, gevolgd door het
// product met de lineaire verandering van straal en hoogte.
Kromme spiraal(P a,P z,double hoek) {
    using C=std::complex<double>;
    // Eenheidsdraaiing exp(i*x) met wis (std::polar gebruikt de cos en sin van het platform).
    const auto draai=[](double x) { return C(wis::cos(x),wis::sin(x)); };
    constexpr int g=12;
    eis(std::abs(hoek)/(pi_d/3)<=(128-1)/g,"te veel knopen voor spiraalgids");
    const int n=std::max(1,int(std::ceil(std::abs(hoek)/(pi_d/3))));
    const double h=hoek/(2*n);
    std::array<C,g> r{};
    r[0]=1;
    for (int m=1;m<g;++m) {
        for (int j=m;j>=0;--j) {
            const C links=j ? r[j-1]*double(j) : C{};
            r[j]=1.+C(0,h/(m*(g-m)))*(links-r[j]*double(m-j));
        }
    }
    Kromme k{g,Rij(g+1,0),{},{}};
    for (int i=0;i<n;++i) {
        const double t=double(i)/n,u=double(i+1)/n;
        const P p=a*(1-t)+z*t,q=a*(1-u)+z*u;
        const C midden=draai(hoek*(t+u)/2);
        for (int j=i?1:0;j<=g;++j) {
            const double v=double(j)/g;
            C xy{};
            if (j<g) xy+=C(p.x,p.y)*r[j]*(1-v);
            if (j>0) xy+=C(q.x,q.y)*r[j-1]*v;
            xy*=midden;
            if (j==0) xy=C(p.x,p.y)*draai(hoek*t);
            if (j==g) xy=C(q.x,q.y)*draai(hoek*u);
            k.p.push_back({xy.real(),xy.imag(),p.z*(1-v)+q.z*v});
        }
        k.k.insert(k.k.end(),g,u);
    }
    k.k.push_back(1);
    k.w.assign(k.p.size(),1);
    return k;
}

void draai_loft(Lichaam& b,const Rij& afm,const Rij& as) {
    eis(afm.size()==4 && *std::min_element(afm.begin(),afm.end())>0 && as.size()==2 &&
        as[0]>0,"ongeldige rechthoeken of hoogte voor gedraaide loft");
    const auto p=rechthoek({afm[0]/2,afm[1]/2,0}),q=rechthoek({afm[2]/2,afm[3]/2,as[0]});
    std::vector<Kromme> gids;
    for (int i=0;i<4;++i) gids.push_back(spiraal(p[i],q[i],as[1]*pi_d/180));
    regelwanden(b,gids);
}

// Uitwendige eenheidsnormaal van de i-de zijde van een linksom
// doorlopen horizontale veelhoek.
P normaal(const Punten& p,std::size_t i) {
    const P d=p[(i+1)%p.size()]-p[i];
    return P{d.y,-d.x,0}/norm(d);
}

// Convex omhulsel van twee convexe veelhoeken in evenwijdige vlakken.
// Koppel elke zijde aan het steunpunt of de hele steunzijde erboven.
// De tweede gang voegt de overblijvende driehoeken toe.
void omhulsel(Lichaam& b,const Punten& onder,const Punten& boven) {
    b.vlak(keer(veelhoek(onder)));
    b.vlak(veelhoek(boven));
    auto zijden=[&](const Punten& p,const Punten& q,bool terug){
        for (std::size_t i=0;i<p.size();++i) {
            const P n=normaal(p,i);
            std::size_t j=0;
            for (std::size_t k=1;k<q.size();++k) if (dot(n,q[k]-q[j])>0) j=k;
            auto steun=[&](std::size_t k){return std::abs(dot(n,q[k]-q[j]))<1e-12;};
            const std::size_t a=(j+q.size()-1)%q.size(),z=(j+1)%q.size();
            Punten vlak{p[i],p[(i+1)%p.size()]};
            if (terug) {
                if (steun(a) || steun(z)) continue;
                std::swap(vlak[0],vlak[1]);
            }
            if (steun(z)) vlak.push_back(q[z]);
            vlak.push_back(q[j]);
            if (steun(a)) vlak.push_back(q[a]);
            b.vlak(veelhoek(vlak));
        }
    };
    zijden(onder,boven,false);
    zijden(boven,onder,true);
}

// Rationale boog met eenheidsrichtingen a en z, hoek kleiner dan pi.
Kromme boog(P c,double r,P a,P z) {
    const double w=norm(a+z)/2;
    eis(w>1e-4,"boog te groot voor een enkele rationale Bezier");
    return bezier({c+a*r,c+(a+z)*(r/(2*w*w)),c+z*r},{1,w,1});
}

void omhulsel(Lichaam& b,const Punten& onder,P centrum,double straal) {
    b.vlak(keer(veelhoek(onder)));
    Lus boven;
    for (std::size_t i=0;i<onder.size();++i) {
        const auto j=(i+1)%onder.size();
        const auto k=boog(centrum,straal,normaal(onder,i),normaal(onder,j));
        b.vlak(veelhoek({onder[i],onder[j],k.p.front()}));
        auto top=k;
        std::fill(top.p.begin(),top.p.end(),onder[j]);
        b.voeg(regel(top,k));
        boven.push_back(k);
    }
    b.vlak(boven);
}

void overgang(Lichaam& b,const Rij& voet,const Rij& top,bool rond) {
    eis(voet.size()==1 && voet.front()>0 && top.size()==(rond?2u:3u) &&
        top.front()>0 && top.back()>0,"ongeldige profielen voor omhulsel");
    const auto onder=rechthoek({voet[0]/2,voet[0]/2,0});
    const double r=top.front(),h=top.back();
    if (rond) omhulsel(b,onder,{0,0,h},r);
    else {
        const double c=top[1];
        eis(c>0 && c<r,"afschuining geeft geen achthoek");
        omhulsel(b,onder,{{-c,-r,h},{c,-r,h},{r,-c,h},{r,c,h},
                          {c,r,h},{-c,r,h},{-r,c,h},{-r,-c,h}});
    }
}

// Product van twee veeltermen in Bernsteinvorm. Vermenigvuldiging met
// de constante 1 in graad n verhoogt de graad met n.
double kies(int n,int k) {
    double r=1;
    for (int i=1;i<=k;++i) r=r*(n-i+1)/i;
    return r;
}

template<class T>
std::vector<T> maal(const std::vector<T>& a,const Rij& b) {
    const int m=int(a.size())-1,n=int(b.size())-1;
    std::vector<T> uit(m+n+1);
    for (int i=0;i<=m;++i) for (int j=0;j<=n;++j)
        uit[i+j]=uit[i+j]+a[i]*(b[j]*kies(m,i)*kies(n,j)/kies(m+n,i+j));
    return uit;
}

// Rationaal normaalstelsel van een kubische Bézier met polynomiale
// snelheid. Het middelpunt en beide eenheidsvectoren hebben dezelfde
// noemer. Dit maakt de veeg van elke rationale profielboog een
// tensorproduct zonder benadering in pad- of profielrichting.
struct Stelsel {
    Punten c,u,v;
    Rij w;

    explicit Stelsel(const Punten& p,bool vlak) {
        Punten d;
        for (int i=0;i<3;++i) d.push_back((p[i+1]-p[i])*3);
        const double a=norm(d[0]),z=norm(d[2]);
        const Rij s{a,dot(d[0],d[1])/a,z};
        const double tol=1e-13*std::min(a*a,z*z);
        // De vijf coëfficiënten van d.d en s², waarvan er al drie
        // overeenstemmen door de keuze van s.
        eis(s[1]>=0 && std::abs(dot(d[1],d[2])-s[1]*z)<=tol &&
            std::abs(dot(d[0],d[2])+2*dot(d[1],d[1])-a*z-2*s[1]*s[1])<=tol,
            "de normaalveeg vereist een kubische Bezier met kwadratische snelheid");
        if (vlak) {
            w=s;
            for (int i=0;i<3;++i) {
                u.push_back({-d[i].y,d[i].x,0});
                v.push_back({0,0,s[i]});
            }
        } else {
            // De halve draai om A+d/s stuurt de vaste eenheidsas A op
            // de raaklijn d/s. Voor x loodrecht op A wordt de teller
            // (sA+d)(d.x)-s(s+A.d)x met noemer s(s+A.d).
            const P as=d[0]/a+d[2]/z;
            eis(norm(as)>1e-8,"tegengestelde eindrichtingen van de normaalveeg");
            const P A=as/norm(as);
            const P dwars=kruis(A,std::abs(A.z)<.7 ? P{0,0,1} : P{1,0,0});
            const P x=dwars/norm(dwars),y=kruis(A,x);
            Punten h;
            Rij dx,dy,ds;
            for (int i=0;i<3;++i) {
                h.push_back(A*s[i]+d[i]);
                dx.push_back(dot(d[i],x));
                dy.push_back(dot(d[i],y));
                ds.push_back(s[i]+dot(d[i],A));
            }
            w=maal(s,ds);
            u=maal(h,dx);
            v=maal(h,dy);
            for (std::size_t i=0;i<w.size();++i) {
                u[i]=u[i]-x*w[i];
                v[i]=v[i]-y*w[i];
            }
        }
        const Rij een(p.size(),1);
        c=maal(p,w);
        u=maal(u,een);
        v=maal(v,een);
        w=maal(w,een);
        const double schaal=*std::max_element(w.begin(),w.end());
        for (std::size_t i=0;i<w.size();++i) {
            eis(w[i]>=schaal*1e-3,"onvoldoende gescheiden gewichten van de normaalveeg");
            c[i]=c[i]/w[i];
            u[i]=u[i]/w[i];
            v[i]=v[i]/w[i];
            w[i]/=schaal;
        }
    }

    Lap draag(const Kromme& k) const {
        const int g=int(w.size())-1;
        Rij knopen(g+1,0);
        knopen.insert(knopen.end(),g+1,1);
        Lap l{k.g,g,k.k,knopen,{},{}};
        for (std::size_t i=0;i<k.p.size();++i) {
            l.p.emplace_back();
            l.w.emplace_back();
            for (std::size_t j=0;j<w.size();++j) {
                l.p.back().push_back(c[j]+u[j]*k.p[i].x+v[j]*k.p[i].y);
                l.w.back().push_back(w[j]*k.w[i]);
            }
        }
        return l;
    }
};

void normaalveeg(Lichaam& b,const Rij& xyz,const Rij& maat,bool rond) {
    eis(maat.size()==1 && maat[0]>0 && xyz.size()==12,
        "verwacht cirkel of vierkant op kubische Bezier");
    const double r=rond ? maat[0] : maat[0]/2;
    Punten p;
    std::vector<spline11::V> pad;
    bool vlak=true;
    for (int i=0;i<12;i+=3) {
        vlak=vlak && xyz[i+2]==xyz[2];
        p.push_back({xyz[i],xyz[i+1],xyz[i+2]});
        pad.push_back({xyz[i],xyz[i+1],xyz[i+2]});
    }
    eis(vlak || rond,"een vierkant vereist een horizontaal normaalpad");
    spline11::toets_normaalpad(pad,r);
    const Stelsel stelsel(p,vlak);
    Lus profiel;
    if (rond) {
        const P as[]={{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}};
        for (int i=0;i<4;++i) profiel.push_back(boog({},r,as[i],as[(i+1)%4]));
        profiel={keten(profiel)};
    } else profiel=veelhoek(rechthoek({r,r,0}));
    Lus begin,eind;
    for (const auto& k:profiel) {
        const auto l=stelsel.draag(k);
        if (!rond && k.p[0].y==k.p[1].y)
            b.vlak({rand(l,0),rand(l,1),rand(l,2),rand(l,3)});
        else b.voeg(l);
        begin.push_back(rand(l,0));
        eind.push_back(keer(rand(l,2)));
    }
    b.vlak(keer(begin));
    b.vlak(eind);
}
} // namespace

void geleiden(Lichaam& b,const spline11::Opdracht& o) {
    const auto& r=o.maten;
    if (o.soort=="normaal") {
        const bool rond=r.count("straal")!=0;
        eis(r.size()==2 && r.count("bezier_xyz") && (rond || r.count("vierkant")),
            "onbekend profiel of pad van normaalveeg");
        normaalveeg(b,r.at("bezier_xyz"),r.at(rond?"straal":"vierkant"),rond);
        return;
    }
    eis(o.soort=="loft","onbekende bewerking met geleiders");
    if (r.size()==1 && r.count("rechthoek_spiegel_bezier"))
        spiegelgids(b,r.at("rechthoek_spiegel_bezier"));
    else if (r.size()==2 && r.count("rechthoek_lineair") && r.count("hoogte_draai"))
        draai_loft(b,r.at("rechthoek_lineair"),r.at("hoogte_draai"));
    else if (r.size()==2 && r.count("omhulsel_vierkant") && (r.count("cirkel") || r.count("achthoek"))) {
        const bool rond=r.count("cirkel")!=0;
        overgang(b,r.at("omhulsel_vierkant"),r.at(rond?"cirkel":"achthoek"),rond);
    } else throw NietOndersteund("onbekende combinatie van loftprofielen");
}
} // namespace wkern::nurbs
