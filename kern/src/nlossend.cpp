// Verenigde blokken met lossing en afgeronde buiten- en binnenhoeken, als NURBS-schil.
#include "nurbs.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {
using Blokken=std::vector<std::pair<P,P>>;
using Cel=std::pair<int,int>;
const P ez{0,0,1};

// Verenig de voeten op een rooster door alle zijvlakken. Als de
// verplaatsingen van twee verschillende roosterlijnen elkaar niet
// bereiken, blijft de volgorde van de randen bij de bewerkingen vast.
std::vector<P> omtrek(const Blokken& blokken,double bereik) {
    Rij x,y;
    for (auto [a,b]:blokken) {
        eis(a.x<b.x && a.y<b.y && a.z==blokken.front().first.z && b.z==blokken.front().second.z,
            "lossende blokken vragen positieve breedten en dezelfde vloer en bovenkant");
        for (auto [p,q]:blokken) {
            double dx=std::min(q.x,b.x)-std::max(p.x,a.x),dy=std::min(q.y,b.y)-std::max(p.y,a.y);
            eis(dx<0 || dy<0 || (dx>0 && dy>0),"losse aanraking van blokken voor het afronden");
        }
        x.insert(x.end(),{a.x,b.x});
        y.insert(y.end(),{a.y,b.y});
    }
    for (auto r:{&x,&y}) {
        std::stable_sort(r->begin(),r->end());
        r->erase(std::unique(r->begin(),r->end()),r->end());
        for (std::size_t i=1;i<r->size();++i)
            eis((*r)[i]-(*r)[i-1]>2*bereik,"onvoldoende ruimte voor afzonderlijke afrondingen");
    }
    int m=int(x.size()),n=int(y.size());
    std::vector<std::vector<bool>> vol(m+1,std::vector<bool>(n+1,false));
    for (int i=1;i<m;++i) for (int j=1;j<n;++j)
        for (auto [a,b]:blokken)
            if (a.x<=x[i-1] && b.x>=x[i] && a.y<=y[j-1] && b.y>=y[j]) vol[i][j]=true;
    std::map<Cel,Cel> rand;
    auto kant=[&](Cel a,Cel b) {
        eis(rand.emplace(a,b).second,"meerdere randen door een enkel hoekpunt");
    };
    for (int i=1;i<m;++i) for (int j=1;j<n;++j) if (vol[i][j]) {
        Cel a{i-1,j-1},b{i,j-1},c{i,j},d{i-1,j};
        if (!vol[i][j-1]) kant(a,b);
        if (!vol[i+1][j]) kant(b,c);
        if (!vol[i][j+1]) kant(c,d);
        if (!vol[i-1][j]) kant(d,a);
    }
    eis(!rand.empty(),"geen omtrek van lossende blokken");
    Cel begin=rand.begin()->first,k=begin;
    std::vector<P> lus,hoek;
    do {
        lus.push_back({x[k.first],y[k.second],blokken.front().first.z});
        auto it=rand.find(k);
        eis(it!=rand.end(),"open voet van lossende blokken");
        k=it->second;
        rand.erase(it);
    } while (k!=begin);
    eis(rand.empty(),"meerdere lussen in de voet van lossende blokken");
    for (std::size_t i=0;i<lus.size();++i) {
        P p=lus[i],a=lus[(i+lus.size()-1)%lus.size()],b=lus[(i+1)%lus.size()];
        if (kruis(p-a,b-p).z!=0) hoek.push_back(p);
    }
    return hoek;
}

// Homogene coördinaten van de doorsnede. Het middelpunt op de
// gekrompen staander ligt op hoogte z/w boven de voet. De uitwendige
// eenheidsnormaal is (x*n+y*ez)/w voor een horizontale zijrichting n.
struct Stand { double x,y,z,w; };
using Traject=std::vector<Stand>;
Traject draaiing(double a,double b,double z) {
    const double w=wis::cos((b-a)/2);
    return {{wis::cos(a),wis::sin(a),z,1},
            {wis::cos((a+b)/2),wis::sin((a+b)/2),z*w,w},
            {wis::cos(b),wis::sin(b),z,1}};
}
struct Koppeling { Kromme in,uit,centrum; Lap rond; double straal; };

// Rond de buitenhoeken door groei met r. Voor een binnenhoek is het
// middelpunt van de sluitbol de snijlijn van de twee vlakken die vanaf
// het gekrompen blok over r+R zijn uitgezet. Hier heeft elke normaal
// dezelfde verticale component. De twee horizontale componenten staan
// loodrecht, zodat het middelpunt in beide richtingen (r+R)*x/w opschuift.
Koppeling koppel(P p,P a,P b,double hoek,double r,double R,const Traject& baan) {
    const bool binnen=kruis(a,b).z<0;
    const double d=binnen?-R:r;
    std::vector<P> c,f,h,A,B,C;
    Rij w;
    for (auto s:baan) {
        P m=p*s.w+ez*s.z-(a+b)*(r*s.w/wis::cos(hoek)+s.z*wis::tan(hoek));
        if (binnen) m=m+((a+b)*s.x+ez*s.y)*(r+R);
        c.push_back(m);
        f.push_back(a*s.x+ez*s.y);
        h.push_back(b*s.x+ez*s.y);
        A.push_back((m+f.back()*d)/s.w);
        B.push_back((m+h.back()*d)/s.w);
        C.push_back(m/s.w);
        w.push_back(s.w);
    }

    // Boog tussen de twee eenheidsnormalen F en H. Neem als gewichten
    // (1,J,J) met J=(1+F.H)/2. Dit is de gewone cirkelboog (1,sqrt(J),1)
    // met een verandering van parameter. Het middenste stuurpunt van
    // de eenheidsboog is (F+H)/(2J). Zo blijven ook de gewichten
    // rationaal als de hoek varieert bij de overgang naar de einden.
    // Schrijf de producten met gemeenschappelijke noemer w^3 uit in
    // de Bernsteinbasis, met J*w^2 = (w^2+y^2)/2.
    int g=int(baan.size())-1,n=3*g;
    Rij knopen(n+1,0);
    knopen.resize(2*n+2,1);
    Lap l{n,2,knopen,{0,0,0,1,1,1},std::vector<std::vector<P>>(n+1,std::vector<P>(3)),
          std::vector<Rij>(n+1,Rij(3))};
    auto kies=[](int graad,int i) {
        double v=1;
        for (int j=1;j<=i;++j) v=v*(graad+1-j)/j;
        return v;
    };
    for (int i=0;i<=g;++i) for (int j=0;j<=g;++j) for (int k=0;k<=g;++k) {
        int t=i+j+k;
        double z=kies(g,i)*kies(g,j)*kies(g,k)/kies(n,t);
        double u=z*w[j]*w[k],v=z*(w[j]*w[k]+baan[j].y*baan[k].y)/2;
        auto& q=l.p[t];
        auto& gewicht=l.w[t];
        q[0]=q[0]+(c[i]+f[i]*d)*u;
        q[1]=q[1]+c[i]*v+(f[i]+h[i])*(u*d/2);
        q[2]=q[2]+(c[i]+h[i]*d)*v;
        gewicht[0]+=w[i]*u;
        gewicht[1]+=w[i]*v;
        gewicht[2]+=w[i]*v;
    }
    for (int i=0;i<=n;++i) for (int j=0;j<3;++j) l.p[i][j]=l.p[i][j]/l.w[i][j];
    return {bezier(A,w),bezier(B,w),bezier(C,w),std::move(l),d};
}

// Meet of het punt en de lokale normaal dezelfde rolbol opleveren
// als de snijlijn van de parallelvlakken. Vermijd de samengevallen zijde.
double rolfout(const Koppeling& k) {
    double fout=0;
    for (int i=0;i<11;++i) {
        double u=(i+.5)/11;
        P c=k.centrum(u);
        for (int j=0;j<=10;++j) {
            Jet s=k.rond(u,j/10.);
            P n=kruis(s.dv,s.du);
            eis(norm(n)>0,"singuliere rolbaan in hoek");
            fout=std::max(fout,norm(s.p-c-n*(k.straal/norm(n))));
        }
    }
    return fout;
}
}

void sluit_prismas(Lichaam& g,const Blokken& blokken,double graden,double buiten,double binnen) {
    eis(!blokken.empty() && blokken.size()<=128,"verwacht één tot 128 blokken");
    const double hoogte=blokken.front().second.z-blokken.front().first.z;
    const double a=graden*pi/180,r=buiten,R=binnen;
    eis(a>=0 && a<pi/2 && r>0 && hoogte>2*r && R>0,"ongeldige lossing, wandhoogte of afronding");
    // De baan in een binnenhoek is een ellips met halve assen
    // sqrt(2)*(r+R) en r+R. De binnenste omhullende mag niet omslaan.
    eis(R<(r+R)/std::sqrt(2.),"sluitbol groter dan de kleinste kromtestraal van de baan");
    const double z0=r,z1=hoogte-r;
    double bereik=std::max(r/wis::cos(a)+z1*wis::tan(a),r+R-r/wis::cos(a)-z0*wis::tan(a));
    auto hoeken=omtrek(blokken,bereik);
    std::size_t m=hoeken.size();
    std::vector<P> normaal;
    for (std::size_t i=0;i<m;++i) {
        auto v=hoeken[(i+1)%m]-hoeken[i];
        normaal.push_back(kruis(v,ez)/norm(v));
    }
    const double x=wis::cos(a),y=wis::sin(a);
    const Traject banen[]={draaiing(-pi/2,a,z0),{{x,y,z0,1},{x,y,z1,1}},draaiing(a,pi/2,z1)};
    for (int deel=0;deel<3;++deel) {
        std::vector<Koppeling> hoekenrij;
        for (std::size_t i=0;i<m;++i)
            hoekenrij.push_back(koppel(hoeken[i],normaal[(i+m-1)%m],normaal[i],a,r,R,banen[deel]));
        Lus eind;
        for (std::size_t i=0;i<m;++i) {
            auto& s=hoekenrij[i].uit;
            auto& t=hoekenrij[(i+1)%m].in;
            auto onder=lijn(s.p.front(),t.p.front()),boven=lijn(s.p.back(),t.p.back());
            if (deel==1) g.vlak({onder,t,keer(boven),keer(s)});
            else {
                g.voeg(regel(s,t),true);
                eind.push_back(deel==0?onder:boven);
            }
        }
        if (deel!=1) g.vlak(deel==0?keer(eind):eind);
        for (auto& k:hoekenrij) {
            g.voeg(k.rond,true);
            double fout=rolfout(k);
            eis(fout<hoogte*1e-8,"fout op de normaal van de rolbaan te groot");
            g.afwijking=std::max(g.afwijking,fout);
        }
    }
}

bool lossend(Lichaam& g,const parameters::W& recept) {
    using parameters::W;
    auto& o=recept.a;
    if (o.size()<2 || o[1].a.empty() || o[1].a.front().s!="blokken") return false;
    auto getal=[](const W& w) {
        eis(w.soort=='#',"getal verwacht bij lossende blokken");
        double x=std::stod(w.s);
        eis(std::isfinite(x),"niet-eindige blokmaat");
        return x;
    };
    auto punt=[&](const W& w) {
        eis(w.a.size()==3,"ligging en afmetingen van blok vragen drie getallen");
        return P{getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
    };
    Blokken blokken;
    for (std::size_t i=1;i<o[1].a.size();++i) {
        auto& b=o[1].a[i].a;
        eis(b.size()==2,"blok vraagt ligging en afmetingen");
        P p=punt(b[0]);
        blokken.push_back({p,p+punt(b[1])});
    }
    eis(o.size()==6 && o[2].a.size()==2 && o[2].a[0].s=="lossing" &&
        o[3].a.size()==3 && o[3].a[0].s=="afrond" && o[3].a[1].s=="alle" &&
        o[4].a.size()==1 && o[4].a[0].s=="verenig" &&
        o[5].a.size()==3 && o[5].a[0].s=="afrond" && o[5].a[1].s=="binnen",
        "verwacht lossing, alle randen afronden, verenigen en binnenhoeken afronden");
    sluit_prismas(g,blokken,getal(o[2].a[1]),getal(o[3].a[2]),getal(o[5].a[2]));
    return true;
}
}
