#include "nurbs.h"
#include "schud.h"
#include "wis.h"
#include <algorithm>
#include <chrono>
#include <cstdio>

namespace wkern::vrij11 {
M hoge_integraal(const std::function<M(double)>& f);
}
namespace wkern::nurbs {
Jet buiten_lap(const Lap&,double u,double v);
namespace {
P eenheid(P p) {
    eis(norm(p)>0,"nulrichting van oppervlak");
    return p/norm(p);
}
// Op een ontaarde zijde van de lap (de pool van een bol, de top van een kegel: een hele zijde is één punt) is
// het raakvlak singulier en de eerste parameter onbepaald. Ligt p daar, dan is dat punt het antwoord; anders
// begint Newton een twaalfde van de zijde naar binnen. Alleen waar lokaal() anders zou weigeren.
bool ontaard_punt(const Jet& j) { const P n=kruis(j.du,j.dv); return !(dot(n,n)>1e-30); }
P van_de_zijde(P q) {
    auto in=[](double x) { return x<=0?1./12:x>=1?11./12:x; };
    return {in(q.x),in(q.y),0};
}
// Kleinste kwadraten in het raakvlak, ook voor een ruimtelijke trim.
P lokaal(Jet j,P d) {
    auto n=kruis(j.du,j.dv);
    eis(dot(n,n)>1e-30,"singulier raakvlak bij trim");
    return {dot(kruis(d,j.dv),n)/dot(n,n),dot(kruis(j.du,d),n)/dot(n,n),0};
}
}

Kaart::Kaart(const Veld& veld,P anker):v(veld) {
    if (v.lap.gu) return;
    if (v.straal) {
        auto d=anker-v.c;
        x=eenheid(d-v.n*dot(d,v.n));
    } else x=eenheid(kruis(v.n,std::abs(v.n.z)<.75?P{0,0,1}:P{1,0,0}));
    y=kruis(v.n,x);
}

Jet Kaart::oppervlak(double a,double b) const {
    auto binnen=[](double t){ return t>=-1e-14 && t<=1+1e-14; };
    if (v.lap.gu) return binnen(a) && binnen(b) ? v.lap(a,b) : buiten_lap(v.lap,a,b);
    if (!v.straal) return {v.c+x*a+y*b,x,y};
    P r=(x*wis::cos(a)+y*wis::sin(a))*v.straal;
    return {v.c+r+v.n*b,kruis(v.n,r),v.n};
}
P Kaart::uv(P p) const {
    if (!v.lap.gu) {
        P d=p-v.c;
        if (v.straal) return {wis::atan2(dot(y,d),dot(x,d)),dot(v.n,d),0};
        return {dot(x,d),dot(y,d),0};
    }
    // Projecteer vanaf de dichtstbijzijnde roosterplek. Houd elke
    // Newtonstap op de getrimde drager, ook tegen een rand.
    if (rooster.empty())
        for (int i=0;i<=6;++i) for (int j=0;j<=6;++j) rooster.push_back(v.lap(i/6.,j/6.).p);
    double best=1e100;
    P q;
    for (int i=0;i<=6;++i) for (int j=0;j<=6;++j) {
        double fout=norm(rooster[std::size_t(i*7+j)]-p);
        if (fout<best) { best=fout; q=P{i/6.,j/6.,0}; }
    }
    {
        // Is het dichtste roosterpunt een ontaarde zijde (pool, top: meer roosterpunten op één plaats, tot op
        // afrondruis), dan zegt het niets over de eerste parameter: begin dan bij het dichtste roosterpunt naast
        // de pool. Zo begint Newton aan de goede kant van de lap (vanaf de verkeerde kant liep hij tegen de pool
        // vast: daar is de eerste raakvector bijna nul en elke stap wordt tegen de rand geklemd).
        const P pool=rooster[std::size_t(int(q.x*6+.5)*7+int(q.y*6+.5))];
        const double eps=1e-12*(1+norm(pool));
        int samen=0;
        for (const P& r:rooster) samen+=norm(r-pool)<=eps;
        if (samen>1 && !(norm(p-pool)<=eps)) {
            double best2=1e100;
            P q2=q;
            for (int i=0;i<=6;++i) for (int k=0;k<=6;++k) {
                const P r=rooster[std::size_t(i*7+k)];
                if (norm(r-pool)<=eps) continue;
                const double fout=norm(r-p);
                if (fout<best2) { best2=fout; q2=P{i/6.,k/6.,0}; }
            }
            q=q2;
        }
    }
    for (int i=0;i<24;++i) {
        auto j=v.lap(q.x,q.y);
        if (ontaard_punt(j)) {
            if (norm(p-j.p)<=1e-12*(1+norm(p))) break;
            q=van_de_zijde(q);
            continue;
        }
        P d=lokaal(j,p-j.p);
        q.x=std::clamp(q.x+d.x,0.,1.);
        q.y=std::clamp(q.y+d.y,0.,1.);
        if (norm(d)<1e-14) break;
    }
    if (!(norm(v.lap(q.x,q.y).p-p)<1e-7)) {
        // Tweede poging van de meting: een randpunt mag tot tol naast de lap liggen.
        if (norm(v.lap(q.x,q.y).p-p)<tol) return q;
        // Een trimrand kan tussen de monsters van de bijsnijding net buiten de lap lopen: zoek dan
        // verder op de voortgezette lap.
        P r=q;
        for (int i=0;i<24;++i) {
            auto j=oppervlak(r.x,r.y);
            P d=lokaal(j,p-j.p);
            r.x=std::clamp(r.x+d.x,-1e-3,1+1e-3);
            r.y=std::clamp(r.y+d.y,-1e-3,1+1e-3);
            if (norm(d)<1e-14) break;
        }
        if (norm(oppervlak(r.x,r.y).p-p)<1e-7) return r;
        // Een lap met veel vakken (een gekrulde contour): het rooster van 7 x 7 kan naast het goede
        // dal beginnen. Dan vanaf het dichtste punt van een rooster met vier monsters per vak.
        auto vakken=[](const Rij& k){ int n=0; for (std::size_t i=1;i<k.size();++i) n+=k[i]>k[i-1]; return n; };
        const int nu=4*vakken(v.lap.ku),nv=4*vakken(v.lap.kv);
        if (nu>6 || nv>6) {
            double beste=1e100;
            P s;
            for (int i=0;i<=nu;++i) for (int j=0;j<=nv;++j) {
                P t{double(i)/nu,double(j)/nv,0};
                double fout=norm(v.lap(t.x,t.y).p-p);
                if (fout<beste) { beste=fout; s=t; }
            }
            for (int i=0;i<24;++i) {
                auto j=oppervlak(s.x,s.y);
                P d=lokaal(j,p-j.p);
                s.x=std::clamp(s.x+d.x,-1e-3,1+1e-3);
                s.y=std::clamp(s.y+d.y,-1e-3,1+1e-3);
                if (norm(d)<1e-14) break;
            }
            if (norm(oppervlak(s.x,s.y).p-p)<1e-7) return s;
        }
    }
    if (!(norm(v.lap(q.x,q.y).p-p)<tol) && omgeving_gezet("WKERN_KLOK"))
        std::fprintf(stderr,"projectie: p (%.17g,%.17g,%.17g) q (%.17g,%.17g) afstand %g\n",p.x,p.y,p.z,q.x,q.y,norm(v.lap(q.x,q.y).p-p));
    eis(norm(v.lap(q.x,q.y).p-p)<tol,"projectie van trim op lap mislukt");
    return q;
}

namespace {
// Integreer op de georiënteerde grens van het lichaam. V = 1/3 ∫ p.n dA.
// De tweede component is positief volgens de uitwendige oriëntatie.
// Eerste momenten (Lichaam::moment): -1 = inhoud; 0, 1, 2 = de integraal van x, y of z over het lichaam,
// als randintegraal van x_k^2 / 2 n_k (divergentie van (x_k^2 / 2) e_k = x_k). Alleen moment() zet het.
thread_local int moment_as=-1;
M flux(Jet j,bool om) {
    auto n=kruis(j.du,j.dv);
    if (moment_as>=0) {
        // De tweede component is alleen de maat voor de stopgrens van de kwadratuur: x_k^2 / 2 |n| (+ |n|), zodat
        // afrondruis op een vlak waar n_k nul is (een cilinder om de x_k-as) niet als slechte convergentie telt.
        const double x=moment_as==0?j.p.x:moment_as==1?j.p.y:j.p.z,nk=moment_as==0?n.x:moment_as==1?n.y:n.z;
        const double a=(x*x/2+1)*norm(n);
        return {x*x*nk/2,om?-a:a};
    }
    return {dot(j.p,n)/3,om?-norm(n):norm(n)};
}
template<class F> M vakken(const Rij& k,const F& f) {
    M m;
    for (std::size_t i=1;i<k.size();++i)
        if (k[i]>k[i-1]) m+=integraal(k[i-1],k[i],f);
    return m;
}
M volledig(const Veld& v) {
    auto& l=v.lap;
    // Maak de absolute stopgrens onafhankelijk van de lengte-eenheid.
    // In het bijzonder kan de flux op een lap van teken wisselen.
    double schaal=0;
    for (auto& rij:l.p) for (P p:rij) schaal=std::max(schaal,norm(p));
    eis(schaal>0,"lap zonder afmetingen");
    const double a=schaal*schaal,b=a*schaal;
    auto som=[](const Rij& k,int g,const std::function<M(double)>& f) {
        if (g>=10 && k.size()==std::size_t(2*g+2)) return hoge_integraal(f);
        return vakken(k,f);
    };
    M m=som(l.ku,l.gu,[&](double u){
        return som(l.kv,l.gv,[&](double t){
            M f=flux(l(u,t),v.om);
            return M{f.v/b,f.a/a};
        });
    })*(v.om?-1:1);
    return {m.v*b,m.a*a,m.dv*b,m.da*a};
}
// Door de projectie van de rand heeft verder halveren bij afrondruis
// geen zin. Vergelijk twee onafhankelijke Gaussregels per deelinterval.
// Werk van de gewone waaier op een lap met binnenknopen: daar kan ze over de knooplijnen lang
// verfijnen voor ze opgeeft. Boven de grens geeft ze meteen op (dan de gedeelde waaier).
thread_local long long rand_werk=0,rand_grens=-1;
// ruis: een absolute ondergrens per eenheid van de parameter (alleen als tweede poging, zie begrensd).
// De integrand is zuiver (de uitkomst hangt alleen van x af, zie RandKaart) en wordt per punt één keer
// berekend: de grove som van een helft is de fijne helft van de ouder (dezelfde getallen, dezelfde
// uitkomst). De berekeningen staan in een vaste volgorde, van links naar rechts (de volgorde van de
// operanden van + ligt in C++ niet vast). De schudtoets (schud.h) rekent de punten in een andere
// volgorde uit en telt ze in de vaste volgorde op: de uitkomst moet gelijk blijven.
M randintegraal(double a,double b,const std::function<M(double)>& f,int diepte,double ruis,const M* bekend) {
    if (rand_grens>=0 && ++rand_werk>rand_grens) throw NietOndersteund("trimkwadratuur: te veel werk voor de gewone waaier");
    constexpr double x[]={.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363};
    constexpr double w[]={.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763};
    auto som=[&](double p,double q) {
        double h=(q-p)/2,m=(p+q)/2;
        M y[8];
        if (schud::aan()) for (std::size_t k:schud::volgorde(8)) y[k]=f(k&1?m+x[k/2]*h:m-x[k/2]*h);
        else for (int k=0;k<8;++k) y[k]=f(k&1?m+x[k/2]*h:m-x[k/2]*h);
        M s;
        for (int i=0;i<4;++i) s+=(y[2*i]+y[2*i+1])*w[i];
        return s*h;
    };
    double t=(a+b)*.5;
    M grof,links,rechts;
    const bool g=bekend!=nullptr;
    if (g) grof=*bekend;
    if (schud::aan()) {
        for (std::size_t k:schud::volgorde(3)) {
            if (k==0 && !g) grof=som(a,b);
            if (k==1) links=som(a,t);
            if (k==2) rechts=som(t,b);
        }
    } else {
        if (!g) grof=som(a,b);
        links=som(a,t);
        rechts=som(t,b);
    }
    M fijn=links+rechts;
    double dv=std::abs(grof.v-fijn.v),da=std::abs(grof.a-fijn.a);
    if (dv+da<=1e-10*(b-a+std::abs(fijn.v)+std::abs(fijn.a))+ruis*(b-a)) {
        fijn.dv+=dv; fijn.da+=da;
        return fijn;
    }
    if (diepte>=14 && omgeving_gezet("WKERN_KWAD_SPOOR"))
        std::fprintf(stderr,"kwadratuur: [%.17g, %.17g] grof (%.17g, %.17g) fijn (%.17g, %.17g) ruis %g\n",a,b,grof.v,grof.a,fijn.v,fijn.a,ruis);
    eis(diepte<14,"trimkwadratuur convergeert onvoldoende");
    M l,r;
    if (schud::munt()) {
        r=randintegraal(t,b,f,diepte+1,ruis,&rechts);
        l=randintegraal(a,t,f,diepte+1,ruis,&links);
    } else {
        l=randintegraal(a,t,f,diepte+1,ruis,&links);
        r=randintegraal(t,b,f,diepte+1,ruis,&rechts);
    }
    return l+r;
}
M randintegraal(double a,double b,const std::function<M(double)>& f,int diepte=0,double ruis=0) {
    return randintegraal(a,b,f,diepte,ruis,nullptr);
}
// Binnenknopen van een knopenrij (elk één keer).
Rij binnenknopen(const Rij& k) {
    Rij uit;
    for (double x:k) if (x>k.front() && x<k.back() && (uit.empty() || x>uit.back())) uit.push_back(x);
    return uit;
}
// Projectie van een punt van een ribbe op de lap, vanuit een vaste tabel langs de ribbe: n + 1 punten
// in volgorde berekend, elk met Newton vanaf het vorige (zoals Kaart::uv, zonder het rooster van 7 x 7;
// lukt het niet binnen 1e-9, dan Kaart::uv). Een vraag bij parameter t begint bij het dichtste
// tabelpunt. De uitkomst hangt zo alleen van t af en niet van wat de kwadratuur eerder vroeg: de
// integrand is zuiver (vroeger begon de projectie bij het vorige gevraagde punt, en dan hing de laatste
// bit af van de volgorde van de berekeningen, die per compiler kan verschillen).
struct RandKaart {
    const Kaart& kaart;
    double t0=0,t1=1;
    std::vector<P> tabel;
    std::vector<char> goed;
    P newton(P r,P p) const {
        for (int i=0;i<24;++i) {
            // Een tabelpunt kan net buiten [0, 1] liggen (op de voortgezette lap): dan daar beginnen.
            auto j=kaart.oppervlak(r.x,r.y);
            if (ontaard_punt(j)) {
                if (norm(p-j.p)<=1e-12*(1+norm(p))) break;
                r=van_de_zijde(r);
                continue;
            }
            P d=lokaal(j,p-j.p);
            r.x=std::clamp(r.x+d.x,0.,1.);
            r.y=std::clamp(r.y+d.y,0.,1.);
            if (norm(d)<1e-14) break;
        }
        return r;
    }
    bool op(P r,P p) const { return norm(kaart.v.lap(r.x,r.y).p-p)<1e-9; }
    RandKaart(const Kaart& kaart_,const Kromme& k):kaart(kaart_) {
        t0=k.k.front(); t1=k.k.back();
        int vakken=0;
        for (std::size_t i=1;i<k.k.size();++i) vakken+=k.k[i]>k.k[i-1];
        const int n=t1>t0?std::max(16,8*vakken):0;
        tabel.resize(std::size_t(n)+1);
        goed.assign(std::size_t(n)+1,0);
        int vorig=-1;
        for (int i=0;i<=n;++i) {
            const P p=k(i==n?t1:t0+(t1-t0)*i/n);
            P r;
            bool ok=false;
            if (vorig>=0) { r=newton(tabel[std::size_t(vorig)],p); ok=op(r,p); }
            if (!ok) {
                try { r=kaart.uv(p); ok=true; }
                catch (const NietOndersteund&) {}
            }
            if (ok) { tabel[std::size_t(i)]=r; goed[std::size_t(i)]=1; vorig=i; }
        }
    }
    // Begin op de rechte tussen de twee omliggende tabelpunten (of bij het dichtste goede).
    P uv(double t,P p) const {
        const int n=int(tabel.size())-1;
        P r;
        bool start=false;
        if (n>0) {
            const double x=std::clamp((t-t0)/(t1-t0)*n,0.,double(n));
            const int i=std::min(int(x),n-1);
            const double f=x-i;
            if (goed[std::size_t(i)] && goed[std::size_t(i)+1]) {
                const P a=tabel[std::size_t(i)],b=tabel[std::size_t(i)+1];
                r=P{a.x+(b.x-a.x)*f,a.y+(b.y-a.y)*f,0};
                start=true;
            } else if (goed[std::size_t(f<.5?i:i+1)]) { r=tabel[std::size_t(f<.5?i:i+1)]; start=true; }
        } else if (goed[0]) { r=tabel[0]; start=true; }
        if (start) {
            r=newton(r,p);
            if (op(r,p)) return r;
        }
        return kaart.uv(p);
    }
};
M langs_ontaarde_zijden(const Lichaam& g,const Veld& v,const Kaart& kaart,P o,const Rij* ku,const Rij* kv);
// Een lap met binnenknopen is over een knooplijn maar eindig glad: de waaier wordt dan gedeeld waar
// een straal een knooplijn kruist (binnenintegraal) en waar de rand een knooplijn kruist of de straal
// door een kruispunt van knooplijnen gaat (randintegraal). Elk stuk is dan glad.
M begrensd_knopen(const Lichaam& g,const Veld& v) {
    auto kromme=[&](int i)->const Kromme& {return g.ribben[std::abs(i)-1].kromme;};
    Kaart kaart(v,kromme(v.lussen.front().front())(.5));
    const Rij ku=binnenknopen(v.lap.ku),kv=binnenknopen(v.lap.kv);
    const P o{.5,.5,0};
    double vloer=0; // tweede poging: absolute ondergrens per stuk van een straal
    M s;
    for (auto& lus:v.lussen) for (int id:lus) {
        auto& k=kromme(id);
        const RandKaart rk(kaart,k);
        auto term=[&](double t) {
            auto [p,d]=k.raak(t);
            auto q=rk.uv(t,p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
            auto u=q-o;
            double jac=kruis(u,r).z*(id>0?1:-1);
            Rij h{0,1};
            for (double x:ku) if (u.x!=0) { double a=(x-o.x)/u.x; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
            for (double y:kv) if (u.y!=0) { double a=(y-o.y)/u.y; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
            std::stable_sort(h.begin(),h.end());
            M m;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                m+=randintegraal(h[i-1],h[i],[&](double x) {
                    P a=o+u*x;
                    return flux(kaart.oppervlak(a.x,a.y),v.om)*(x*jac);
                },0,vloer/(h[i]-h[i-1]));
            return m;
        };
        // Tekenwissels van: rand min knooplijn, en de straal ten opzichte van elk kruispunt.
        auto waarden=[&](double t) {
            P q=rk.uv(t,k(t));
            Rij f;
            for (double x:ku) f.push_back(q.x-x);
            for (double y:kv) f.push_back(q.y-y);
            for (double x:ku) for (double y:kv) f.push_back((x-o.x)*(q.y-o.y)-(y-o.y)*(q.x-o.x));
            return f;
        };
        for (std::size_t j=1;j<k.k.size();++j) {
            const double a=k.k[j-1],b=k.k[j];
            if (!(a<b)) continue;
            Rij breuk{a,b};
            constexpr int n=16;
            Rij vorig=waarden(a);
            for (int i=1;i<=n;++i) {
                const double t0=a+(b-a)*(i-1)/n,t1=i==n?b:a+(b-a)*i/n;
                Rij nu=waarden(t1);
                for (std::size_t c=0;c<nu.size();++c) {
                    if (!((vorig[c]<0 && nu[c]>0) || (vorig[c]>0 && nu[c]<0))) continue;
                    double lo=t0,hi=t1;
                    const bool stijgt=nu[c]>0;
                    for (int it=0;it<50;++it) {
                        const double m=(lo+hi)/2;
                        ((waarden(m)[c]>0)==stijgt?hi:lo)=m;
                    }
                    const double w=(lo+hi)/2;
                    if (w>a+1e-12*(b-a) && w<b-1e-12*(b-a)) breuk.push_back(w);
                }
                vorig=std::move(nu);
            }
            std::stable_sort(breuk.begin(),breuk.end());
            for (std::size_t i=1;i<breuk.size();++i)
                if (breuk[i]>breuk[i-1]) {
                    try { s+=randintegraal(breuk[i-1],breuk[i],term); }
                    catch (const NietOndersteund&) {
                        // Tweede poging, zoals in de gewone waaier: op een heel kort vak van de rand (een
                        // rolbalvlak met een smal stuk tussen twee knooplijnen) blijft de afrondruis van
                        // de binnenintegralen en van de afgeleide van de rand (een pasvorm door punten op
                        // 1e-5 van elkaar) boven de relatieve grens. Ondergrens 1e-10 van de grootte van de
                        // integrand, en voor het hele vak 1e-13 van de maat tot de derde macht.
                        double grootte=0,maat=1;
                        for (int c=0;c<=32;++c) {
                            const double tc=breuk[i-1]+(breuk[i]-breuk[i-1])*c/32;
                            auto [p,d]=k.raak(tc);
                            maat=std::max(maat,1+norm(p));
                            auto q=rk.uv(tc,p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
                            auto u=q-o;
                            const double jj=std::abs(u.x*r.y)+std::abs(u.y*r.x);
                            for (double h:{0.,.5,1.}) {
                                M f=flux(kaart.oppervlak(o.x+u.x*h,o.y+u.y*h),v.om);
                                grootte=std::max(grootte,(std::abs(f.v)+std::abs(f.a))*jj);
                            }
                        }
                        const double lengte=breuk[i]-breuk[i-1];
                        // Een straal die een smal vak van de lap kruist (zelfde oorzaak: de afgeleide van de
                        // lap is daar ruis op 1e-8): per stuk van de straal 1e-12 van de maat tot de derde.
                        vloer=1e-12*maat*maat*maat;
                        struct Terug { double& x; ~Terug() { x=0; } } terug{vloer};
                        s+=randintegraal(breuk[i-1],breuk[i],term,0,std::max(1e-10*grootte,1e-13*maat*maat*maat/lengte));
                    }
                }
        }
    }
    // Het stuk langs een ontaarde zijde (een lus door de pool), zoals in de gewone waaier: zonder dat stuk mat de
    // gedeelde waaier een bijgesneden bolkwart met de pool als hoek een kwart te klein (stil; de zelfcontrole
    // van snijden met een vlak zag het).
    s+=langs_ontaarde_zijden(g,v,kaart,o,&ku,&kv);
    return s;
}
// Stroken in plaats van een waaier, voor een lap met veel knooplijnen in één richting (een rolbalvlak
// langs een lange ribbe, een regelvlak): een straal van de waaier kruist ze bijna allemaal, een strook
// langs de andere richting geen enkele. Met G(u, v) = de integraal van de flux langs de strook vanaf
// het midden (dG/dv = flux) is de integraal over het vlak de kringintegraal van -G du (Green); in de
// andere richting +G dv. De rand breekt waar hij een knooplijn kruist.
// Een vak van de lap of van de rand smaller dan 1e-4 is afrondruis in de afgeleide (een pasvorm door
// punten op 1e-5 van elkaar): daar geldt een absolute ondergrens (1e-12 van de maat tot de derde macht
// per stuk van een strook, 1e-13 per stuk van de rand) naast de relatieve grens. Lukt een stuk van de
// rand anders niet, dan een tweede poging met die ondergrens voor al zijn stroken.
M begrensd_stroken(const Lichaam& g,const Veld& v) {
    auto kromme=[&](int i)->const Kromme& {return g.ribben[std::abs(i)-1].kromme;};
    Kaart kaart(v,kromme(v.lussen.front().front())(.5));
    const Rij ku=binnenknopen(v.lap.ku),kv=binnenknopen(v.lap.kv);
    const bool langs_v=ku.size()>=kv.size(); // de strook loopt langs v (vaste u)
    const Rij& dwars=langs_v?ku:kv;          // knopen van de vaste parameter
    const Rij& langs=langs_v?kv:ku;          // knopen die een strook kruist
    constexpr double midden=.5,smal=1e-4;
    double maat=1;
    for (auto& rij:v.lap.p) for (P p:rij) maat=std::max(maat,1+norm(p));
    const double grond=1e-12*maat*maat*maat;
    bool overal=false; // tweede poging: de ondergrens voor elk stuk
    // Breedte van het knopenvak van de vaste parameter rond x.
    auto vak=[&](double x) {
        auto it=std::upper_bound(dwars.begin(),dwars.end(),x);
        const double hi=it==dwars.end()?1.:*it,lo=it==dwars.begin()?0.:*std::prev(it);
        return hi-lo;
    };
    M s;
    for (auto& lus:v.lussen) for (int id:lus) {
        auto& k=kromme(id);
        const RandKaart rk(kaart,k);
        auto term=[&](double t) {
            auto [p,d]=k.raak(t);
            auto q=rk.uv(t,p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
            const double vast=langs_v?q.x:q.y,eind=langs_v?q.y:q.x;
            // Oplopend integreren; van het midden omlaag keert het teken.
            const double factor=(langs_v?-r.x:r.y)*(id>0?1:-1)*(eind<midden?-1:1);
            Rij h{midden,eind};
            for (double x:langs) if ((x-midden)*(x-eind)<0) h.push_back(x);
            std::stable_sort(h.begin(),h.end());
            const bool ruis=overal || vak(vast)<smal;
            M m;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1]) {
                const double w=h[i]-h[i-1];
                m+=randintegraal(h[i-1],h[i],[&](double x) {
                    return flux(langs_v?kaart.oppervlak(vast,x):kaart.oppervlak(x,vast),v.om)*factor;
                },0,ruis || w<smal?grond/w:0.);
            }
            return m;
        };
        auto waarden=[&](double t) {
            P q=rk.uv(t,k(t));
            Rij f;
            for (double x:ku) f.push_back(q.x-x);
            for (double y:kv) f.push_back(q.y-y);
            return f;
        };
        for (std::size_t j=1;j<k.k.size();++j) {
            const double a=k.k[j-1],b=k.k[j];
            if (!(a<b)) continue;
            Rij breuk{a,b};
            constexpr int n=16;
            Rij vorig=waarden(a);
            for (int i=1;i<=n;++i) {
                const double t0=a+(b-a)*(i-1)/n,t1=i==n?b:a+(b-a)*i/n;
                Rij nu=waarden(t1);
                for (std::size_t c=0;c<nu.size();++c) {
                    if (!((vorig[c]<0 && nu[c]>0) || (vorig[c]>0 && nu[c]<0))) continue;
                    double lo=t0,hi=t1;
                    const bool stijgt=nu[c]>0;
                    for (int it=0;it<50;++it) {
                        const double m=(lo+hi)/2;
                        const P q=rk.uv(m,k(m));
                        const double f=c<ku.size()?q.x-ku[c]:q.y-kv[c-ku.size()];
                        ((f>0)==stijgt?hi:lo)=m;
                    }
                    const double w=(lo+hi)/2;
                    if (w>a+1e-12*(b-a) && w<b-1e-12*(b-a)) breuk.push_back(w);
                }
                vorig=std::move(nu);
            }
            std::stable_sort(breuk.begin(),breuk.end());
            for (std::size_t i=1;i<breuk.size();++i) if (breuk[i]>breuk[i-1]) {
                const double lengte=breuk[i]-breuk[i-1];
                const double tm=(breuk[i-1]+breuk[i])/2;
                const P q=rk.uv(tm,k(tm));
                if (b-a<smal || vak(langs_v?q.x:q.y)<smal) {
                    s+=randintegraal(breuk[i-1],breuk[i],term,0,.1*grond/lengte);
                    continue;
                }
                try { s+=randintegraal(breuk[i-1],breuk[i],term); }
                catch (const NietOndersteund&) {
                    overal=true;
                    struct Terug { bool& x; ~Terug() { x=false; } } terug{overal};
                    s+=randintegraal(breuk[i-1],breuk[i],term,0,4*grond);
                }
            }
        }
    }
    return s;
}
// Een lus door een ontaarde zijde van de lap (de pool van een bol of de top van een kegel, waar een hele
// zijde van de lap één punt is): daar springt de kaart van de parameter waarmee de ene ribbe aankomt naar die
// waarmee de volgende vertrekt. In de kaart loopt de rand van het gebied dan langs die zijde; dat stuk telt mee
// in de waaier (de flux is er nul, de stralen ernaartoe niet). Zonder sprong verandert er niets. Met knopen (de
// gedeelde waaier): elke straal gedeeld waar hij een binnenknoop van de lap kruist, zoals daar.
M langs_ontaarde_zijden(const Lichaam& g,const Veld& v,const Kaart& kaart,P o,const Rij* ku=nullptr,const Rij* kv=nullptr) {
    const auto& l=v.lap;
    const std::size_t nu=l.p.size(),nv=l.p.front().size();
    double maat=1;
    for (auto& rij:l.p) for (P q:rij) maat=std::max(maat,norm(q));
    const double tol=1e-12*maat;
    // zijde: vaste parameter (0: u, 1: v) en zijn waarde; ontaard als alle polen samenvallen
    struct Zijde { int as; double w; P punt; };
    std::vector<Zijde> ontaard;
    auto toets=[&](int as,std::size_t vast,double w) {
        const P a=as==0?l.p[vast][0]:l.p[0][vast];
        const std::size_t n=as==0?nv:nu;
        for (std::size_t i=1;i<n;++i) if (norm((as==0?l.p[vast][i]:l.p[i][vast])-a)>tol) return;
        ontaard.push_back({as,w,a});
    };
    toets(0,0,0); toets(0,nu-1,1); toets(1,0,0); toets(1,nv-1,1);
    M s;
    if (ontaard.empty()) return s;
    auto kromme=[&](int i)->const Kromme& {return g.ribben[std::abs(i)-1].kromme;};
    // Parameter in de kaart waarmee een ribbe in haar eindpunt (eind) of beginpunt aankomt: lineair
    // doorgetrokken uit twee punten vlak ervoor (in het punt zelf is de kaart onbepaald).
    auto grens=[&](const Kromme& k,bool eind) {
        const double h1=1e-5,h2=2e-5;
        const P a=kaart.uv(k(eind?1-h1:h1)),b=kaart.uv(k(eind?1-h2:h2));
        return a*2.-b;
    };
    // Bij een korte ribbe (een stuk van 6e-7 mm tot de pool, uit een snijpunt vlak bij de pool) liggen die punten zo
    // dicht bij de pool dat elke eerste parameter de projectie haalt: de kaart zegt daar niets meer, en de waaier mat
    // stil een verkeerd stuk. Dan de parameter uit de raakrichting van de ribbe in de pool: langs de ontaarde zijde is
    // de afgeleide dwars op de zijde een richting in het raakvlak die met de parameter langs de zijde draait (bij een
    // omwentelingsvlak de meridiaan); de ribbe komt aan waar die richting de hare is. Lukt dat niet, dan weigeren.
    auto via_raaklijn=[&](const Kromme& k,bool eind,const Zijde& z)->P {
        P T=k.raak(eind?1.:0.).second*(eind?-1.:1.);
        eis(norm(T)>0,"trim: ribbe zonder richting in een pool");
        auto D=[&](double s) {
            const Jet j=z.as==0?l(z.w,s):l(s,z.w);
            const P d=z.as==0?j.du:j.dv;
            return z.w==0?d:d*-1.;
        };
        const P d0=D(0),dm=D(.5);
        P n=kruis(d0,dm);
        eis(norm(d0)>0 && norm(n)>0,"trim: kaart in een pool onbepaald");
        n=n/norm(n);
        const P e1=d0/norm(d0),e2=kruis(n,e1);
        auto hoek=[&](P d) { return wis::atan2(dot(d,e2),dot(d,e1)); };
        const double doel=hoek(T),eindhoek=hoek(D(1));
        eis(doel>=-1e-12 && doel<=eindhoek+1e-12 && eindhoek>0,
            "trim: ribbe komt buiten de lap in een pool aan");
        double lo=0,hi=1;
        for (int it=0;it<60;++it) { const double m=(lo+hi)/2; (hoek(D(m))<doel?lo:hi)=m; }
        const double s=(lo+hi)/2;
        return z.as==0?P{z.w,s,0}:P{s,z.w,0};
    };
    auto aankomst=[&](const Kromme& k,bool eind,const Zijde& z) {
        if (norm(k(eind?1-2e-5:2e-5)-z.punt)<1e-10*maat) return via_raaklijn(k,eind,z);
        return grens(k,eind);
    };
    for (auto& lus:v.lussen) for (std::size_t i=0;i<lus.size();++i) {
        const int a=lus[i],b=lus[(i+1)%lus.size()];
        const Kromme& ka=kromme(a);
        const P p=a>0?ka.p.back():ka.p.front();
        for (auto& z:ontaard) {
            if (norm(p-z.punt)>1e-9*maat) continue;
            P qa=aankomst(ka,a>0,z),qb=aankomst(kromme(b),b<0,z);
            (z.as==0?qa.x:qa.y)=z.w;
            (z.as==0?qb.x:qb.y)=z.w;
            qa.z=qb.z=0;
            const P r=qb-qa;
            if (!(norm(r)>1e-9)) break;
            if (omgeving_gezet("WKERN_WAAIER_SPOOR"))
                std::fprintf(stderr,"waaier: ontaarde zijde %d=%g van (%.6f,%.6f) naar (%.6f,%.6f)\n",z.as,z.w,qa.x,qa.y,qb.x,qb.y);
            s+=randintegraal(0,1,[&](double t) {
                const P q=qa+r*t,u=q-o;
                const double jac=kruis(u,r).z;
                Rij h{0,1};
                if (ku) for (double x:*ku) if (u.x!=0) { double a=(x-o.x)/u.x; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
                if (kv) for (double y:*kv) if (u.y!=0) { double a=(y-o.y)/u.y; if (a>1e-12 && a<1-1e-12) h.push_back(a); }
                std::stable_sort(h.begin(),h.end());
                M m;
                for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                    m+=randintegraal(h[i-1],h[i],[&](double x) {
                        const P a=o+u*x;
                        return flux(kaart.oppervlak(a.x,a.y),v.om)*(x*jac);
                    });
                return m;
            });
            break;
        }
    }
    return s;
}
// Eerste moment over een vlak vlak (moment_as >= 0) zonder waaier: X = c + x a + y b is lineair in de kaart, dus
// de integrand X_k^2 / 2 n_k is een veelterm en heeft een primitieve in a, F(a, b) = n_k / 2 * a (B² + A a B +
// A² a² / 3) met A = x_k, B = c_k + y_k b. Green: de integraal over het vlak is de kringintegraal van F db. Geen
// middelpunt van een waaier: een rand door dat middelpunt (een hoekpunt van het vlak) gaf daar alleen afrondruis,
// vermenigvuldigd met x_k^2, en de kwadratuur convergeerde niet. Tweede component: de maat (x_k^2 / 2 + 1) |n|.
M vlak_moment(const Kaart& kaart,const Veld& v,P q,P r) {
    const P n=kruis(kaart.x,kaart.y);
    auto as=[](P p) { return moment_as==0?p.x:moment_as==1?p.y:p.z; };
    const double A=as(kaart.x),B=as(v.c)+as(kaart.y)*q.y,a=q.x;
    const double I=a*(B*B+A*a*B+A*A*a*a/3);
    const double maat=(I/2+a)*norm(n);
    return M{I*as(n)/2,v.om?-maat:maat}*r.y;
}
M begrensd(const Lichaam& g,const Veld& v) {
    auto kromme=[&](int i)->const Kromme& {return g.ribben[std::abs(i)-1].kromme;};
    Kaart kaart(v,kromme(v.lussen.front().front())(.5));
    M s;
    // Een gerichte waaier in de parameterkaart. Ook buiten de lus
    // overlappende sectoren vallen tegen elkaar weg, net als de gaten.
    P o=v.lap.gu?P{.5,.5,0}:P{};
    for (auto& lus:v.lussen) for (int id:lus) {
        auto& k=kromme(id);
        auto term=[&](double t) {
            auto [p,d]=k.raak(t);
            auto q=kaart.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
            auto u=q-o;
            double jac=kruis(u,r).z*(id>0?1:-1);
            if (!v.lap.gu && !v.straal && moment_as<0) return flux(kaart.oppervlak(q.x,q.y),v.om)*(jac*.5);
            if (!v.lap.gu && !v.straal) return vlak_moment(kaart,v,q,r)*(id>0?1.:-1.);
            return randintegraal(0,1,[&](double h) {
                P a=o+u*h;
                return flux(kaart.oppervlak(a.x,a.y),v.om)*(h*jac);
            });
        };
        // Tweede poging als een vak niet convergeert. De integrand is een verschil van producten
        // (u x r): waar hij nul wordt, blijft de afrondruis van die producten over. Ondergrens 1e-10
        // van hun grootte. Een vak dat niets bijdraagt is alleen ruis: een rib die in de kaart recht
        // door het middelpunt van de waaier loopt (u evenwijdig aan r), of een knopenvak waarin de rib
        // op een punt blijft (een vak van 1e-16 na het knippen), of een vak waarvan de bijdrage onder
        // 1e-12 van de maat tot de derde macht blijft (een bijna ontaard stuk van een gemarcheerde
        // snijlijn: daar is de integrand ruis op ruis). Een randpunt mag dan tot 1e-6 naast
        // de lap liggen (passingsfout van een benaderd rolbalvlak), en de straal van de waaier wordt
        // gedeeld waar hij een binnenknoop van de lap kruist (een naad met een knik in de afgeleide).
        auto term_knopen=[&](double t) {
            auto [p,d]=k.raak(t);
            auto q=kaart.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
            auto u=q-o;
            double jac=kruis(u,r).z*(id>0?1:-1);
            if (!v.lap.gu && !v.straal && moment_as<0) return flux(kaart.oppervlak(q.x,q.y),v.om)*(jac*.5);
            if (!v.lap.gu && !v.straal) return vlak_moment(kaart,v,q,r)*(id>0?1.:-1.);
            std::vector<double> h{0,1};
            if (v.lap.gu) for (int as=0;as<2;++as) {
                const double c=as?o.y:o.x,du=as?u.y:u.x;
                if (du!=0) for (double kn:as?v.lap.kv:v.lap.ku) {
                    const double x=(kn-c)/du;
                    if (kn>0 && kn<1 && x>0 && x<1) h.push_back(x);
                }
            }
            std::stable_sort(h.begin(),h.end());
            M som;
            for (std::size_t i=1;i<h.size();++i) if (h[i]>h[i-1])
                som+=randintegraal(h[i-1],h[i],[&](double x) {
                    P a=o+u*x;
                    return flux(kaart.oppervlak(a.x,a.y),v.om)*(x*jac);
                });
            return som;
        };
        auto tweede=[&](double a,double b) {
            kaart.tol=1e-6;
            bool radiaal=true,punt=true;
            double grootte=0,maat=1;
            const P p0=k(a);
            for (int i=0;i<=32;++i) {
                auto [p,d]=k.raak(a+(b-a)*i/32);
                auto q=kaart.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
                auto u=q-o;
                const double j=std::abs(u.x*r.y)+std::abs(u.y*r.x);
                radiaal=radiaal && std::abs(kruis(u,r).z)<=1e-9*j;
                punt=punt && norm(p-p0)<=1e-12*(1+norm(p0));
                maat=std::max(maat,1+norm(p));
                for (double h:{0.,.5,1.}) {
                    M f=flux(kaart.oppervlak(o.x+u.x*h,o.y+u.y*h),v.om);
                    grootte=std::max(grootte,(std::abs(f.v)+std::abs(f.a))*j);
                }
            }
            const bool niets=radiaal || punt || (b-a)*grootte<=1e-12*maat*maat*maat;
            M m=niets?M{}:randintegraal(a,b,term_knopen,0,1e-10*grootte);
            kaart.tol=1e-7;
            return m;
        };
        // Eerste moment over een vlak vlak (vlak_moment): de integrand F(a, b) db/dt draagt de afronding van zijn
        // termen: a en db/dt zijn verschillen van coördinaten en afgeleiden ter grootte van |q| en |r|. Langs een rand
        // waar a of db/dt exact nul is (een rand door de oorsprong van de kaart, of evenwijdig aan a) is de integrand
        // alleen die ruis, en de vaste ondergrens van de kwadratuur (1e-10 per eenheid van de parameter) ligt eronder.
        // Ondergrens hier: 1e-13 van de grootte van de termen, (|B| + |A| w + 1)² w |r| met w = |a| + |b| + 1, per vak
        // bemonsterd (de afronding van de integrand met ruime marge, geen tolerantie op de uitkomst).
        const bool vlak_mom=!v.lap.gu && !v.straal && moment_as>=0;
        for (std::size_t j=1;j<k.k.size();++j)
            if (k.k[j-1]<k.k[j]) {
                M m;
                if (vlak_mom) {
                    auto as=[](P p) { return moment_as==0?p.x:moment_as==1?p.y:p.z; };
                    double grootte=0;
                    for (int i=0;i<=16;++i) {
                        auto [p,d]=k.raak(k.k[j-1]+(k.k[j]-k.k[j-1])*i/16);
                        const P q=kaart.uv(p),r=lokaal(kaart.oppervlak(q.x,q.y),d);
                        const double w=std::abs(q.x)+std::abs(q.y)+1;
                        const double B=std::abs(as(v.c))+std::abs(as(kaart.y))*std::abs(q.y),A=std::abs(as(kaart.x));
                        grootte=std::max(grootte,(B+A*w+1)*(B+A*w+1)*w*norm(r));
                    }
                    m=randintegraal(k.k[j-1],k.k[j],term,0,1e-13*grootte);
                } else
                try { m=randintegraal(k.k[j-1],k.k[j],term); }
                catch (const NietOndersteund&) { m=tweede(k.k[j-1],k.k[j]); }
                if (omgeving_gezet("WKERN_WAAIER_SPOOR")) {
                    const P a=kaart.uv(k(k.k[j-1])),b=kaart.uv(k(k.k[j]));
                    std::fprintf(stderr,"waaier: ribbe %d vak %zu uv (%.6f,%.6f)->(%.6f,%.6f) v %.9g a %.9g\n",id,j,a.x,a.y,b.x,b.y,m.v,m.a);
                }
                s+=m;
            }
    }
    if (v.lap.gu) s+=langs_ontaarde_zijden(g,v,kaart,o);
    return s;
}
}
namespace {
const Kromme& ribben_kromme(const Lichaam& g,int id) { return g.ribben[std::abs(id)-1].kromme; }
// Kruist een trimrand van v een binnenknoop van zijn lap binnen een vak van de rand (een tekenwissel van q - knoop
// tussen twee monsters van hetzelfde vak)? Een knoop van de rand zelf op de knooplijn telt niet (daar breekt de
// kwadratuur al).
bool rand_kruist_knoop(const Lichaam& g,const Veld& v) {
    const Rij ku=binnenknopen(v.lap.ku),kv=binnenknopen(v.lap.kv);
    if (ku.empty() && kv.empty()) return false;
    Kaart kaart(v,ribben_kromme(g,v.lussen.front().front())(.5));
    for (auto& lus:v.lussen) for (int id:lus) {
        const auto& k=ribben_kromme(g,id);
        for (std::size_t j=1;j<k.k.size();++j) {
            const double a=k.k[j-1],b=k.k[j];
            if (!(a<b)) continue;
            constexpr int n=16;
            P vorig{};
            for (int i=0;i<=n;++i) {
                P q;
                try { q=kaart.uv(k(a+(b-a)*i/n)); } catch (const NietOndersteund&) { return false; } // de gewone route beslist
                if (i>0) {
                    for (double x:ku) if ((vorig.x-x)*(q.x-x)<0) return true;
                    for (double y:kv) if ((vorig.y-y)*(q.y-y)<0) return true;
                }
                vorig=q;
            }
        }
    }
    return false;
}
// Volgt de enige lus van een lap precies de rand van de lap (door de vier hoeken, elk randpunt op een
// zijde)? Dan is het vlak de hele lap, ook als de randkrommen andere krommen zijn (exacte cirkels op een
// gepast regelvlak). Alleen als terugval: een hoek met een keerpunt (de afgeleide van de lap nul) maakt
// de randintegraal van de waaier singulier, de kwadratuur over de lap niet.
bool lus_is_rand(const Lichaam& g,const Veld& v) {
    if (!v.lap.gu || v.lussen.size()!=1) return false;
    double maat=1;
    for (auto& rij:v.lap.p) for (P q:rij) maat=std::max({maat,std::abs(q.x),std::abs(q.y),std::abs(q.z)});
    const double tol=1e-9*maat;
    Kaart kaart(v,ribben_kromme(g,v.lussen.front().front())(.5));
    int hoeken=0;
    for (double u:{0.,1.}) for (double w:{0.,1.}) {
        P c=v.lap(u,w).p;
        for (int id:v.lussen.front()) {
            const auto& k=ribben_kromme(g,id);
            if (norm(k(0)-c)<=tol || norm(k(1)-c)<=tol) { ++hoeken; break; }
        }
    }
    if (hoeken!=4) return false;
    for (int id:v.lussen.front()) {
        const auto& k=ribben_kromme(g,id);
        for (int i=0;i<=16;++i) {
            P q=k(i/16.),w=kaart.uv(q);
            const double z=std::min({std::abs(w.x),std::abs(1-w.x),std::abs(w.y),std::abs(1-w.y)});
            if (!(z<=1e-9) || !(norm(v.lap(w.x,w.y).p-q)<=tol)) return false;
        }
    }
    return true;
}
}
Bouw Lichaam::meet_en_trianguleer(bool met_net) const {
    toets();
    Bouw b;
    const bool tijd=omgeving_gezet("WKERN_KLOK");
    auto t0=std::chrono::steady_clock::now();
    auto sinds=[](auto t){ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count(); };
    // De schudtoets meet de vlakken in een andere volgorde; de som blijft in de volgorde van de vlakken.
    std::vector<M> per_vlak(velden.size());
    std::vector<const char*> route(velden.size(),"waaier");
    for (std::size_t vi:schud::volgorde(velden.size())) {
        auto& v=velden[vi];
        auto tv=std::chrono::steady_clock::now();
        M m;
        try {
        try {
        if (v.volledig) { m=volledig(v); route[vi]="volledig"; }
        else if (v.lap.gu && (!binnenknopen(v.lap.ku).empty() || !binnenknopen(v.lap.kv).empty())) {
            // Veel knooplijnen in één richting (een rolbalvlak langs een lange ribbe, een regelvlak):
            // meteen stroken langs de andere richting (zie begrensd_stroken); de waaier verfijnt daar
            // lang over de knooplijnen voor ze opgeeft. Anders eerst de gewone waaier (bestaande
            // uitkomsten blijven gelijk), dan de gedeelde.
            // Werkgrens van de gewone waaier: de gevallen van de bank die ermee slagen hebben er hoogstens
            // enkele honderden deelintegralen nodig; daarboven geeft ze op (de gedeelde waaier volgt).
            struct Grens { Grens() { rand_werk=0; rand_grens=2000; } ~Grens() { rand_grens=-1; } };
            bool gelukt=false;
            const std::size_t nu=binnenknopen(v.lap.ku).size(),nv=binnenknopen(v.lap.kv).size();
            if (std::max(nu,nv)>=12 && std::min(nu,nv)<=2) {
                try { m=begrensd_stroken(*this,v); gelukt=true; route[vi]="stroken"; }
                catch (const NietOndersteund& x) {
                    if (tijd) std::fprintf(stderr,"meting: vlak %zu stroken: %s\n",std::size_t(&v-&velden[0]),x.what());
                }
            }
            // Kruist een trimrand een binnenknoop van de lap binnen een van zijn eigen vakken, dan heeft de integrand
            // langs die rand daar een knik: de gewone waaier kan dan schijnbaar convergeren (twee Gaussregels die even
            // fout zijn; een snede 5e-4 mm in een mantel: 4e-6 te veel oppervlakte). Dan meteen de gedeelde waaier.
            if (!gelukt && rand_kruist_knoop(*this,v)) {
                // Weigert de gedeelde waaier (een projectie van de rand), dan de gewone zoals voorheen.
                try { m=begrensd_knopen(*this,v); gelukt=true; route[vi]="knopen"; }
                catch (const NietOndersteund&) {}
            }
            if (!gelukt) {
                Grens grens;
                try { m=begrensd(*this,v); gelukt=true; }
                catch (const NietOndersteund&) {}
            }
            if (!gelukt) { m=begrensd_knopen(*this,v); route[vi]="knopen"; }
        } else m=begrensd(*this,v);
        } catch (const NietOndersteund&) {
            if (!lus_is_rand(*this,v)) throw;
            m=volledig(v);
        }
        } catch (const std::exception& x) {
            if (tijd) {
                std::fprintf(stderr,"meting: vlak %zu %s faalt: %s; lap %dx%d polen %zux%zu knopen %zu %zu\n",std::size_t(&v-&velden[0]),
                             v.lap.gu?"lap":v.straal?"cilinder":"vlak",x.what(),v.lap.gu,v.lap.gv,v.lap.p.size(),
                             v.lap.p.empty()?0:v.lap.p[0].size(),v.lap.ku.size(),v.lap.kv.size());
                for (auto& l:v.lussen) for (int id:l) {
                    auto& k=ribben_kromme(*this,id);
                    std::fprintf(stderr,"   ribbe %d graad %d polen %zu (%.4f,%.4f,%.4f)-(%.4f,%.4f,%.4f)\n",id,k.g,k.p.size(),
                                 k.p.front().x,k.p.front().y,k.p.front().z,k.p.back().x,k.p.back().y,k.p.back().z);
                }
            }
            throw;
        }
        if (omgeving_gezet("WKERN_WAAIER_SPOOR"))
            std::fprintf(stderr,"meting: vlak %zu %s route %s v %.9g a %.9g volledig %d\n",vi,v.lap.gu?"lap":v.straal?"cilinder":"vlak",
                         route[vi],m.v,m.a,int(v.volledig));
        eis(m.a>0,"negatief of leeg begrensd vlak");
        if (tijd && sinds(tv)>.02) {
            std::size_t vakken=0,ribben=0;
            for (auto& l:v.lussen) for (int id:l) {
                auto& k=ribben_kromme(*this,id);
                ++ribben;
                for (std::size_t j=1;j<k.k.size();++j) vakken+=k.k[j]>k.k[j-1];
            }
            std::fprintf(stderr,"meting: vlak %zu %s %.3f s opp %.3f, %zu ribben met %zu vakken\n",std::size_t(&v-&velden[0]),
                         v.lap.gu?"lap":v.straal?"cilinder":"vlak",sinds(tv),m.a,ribben,vakken);
            if (omgeving_gezet("WKERN_KLOK_RIBBEN")) for (auto& l:v.lussen) for (int id:l) {
                auto& k=ribben_kromme(*this,id);
                std::size_t n=0;
                for (std::size_t j=1;j<k.k.size();++j) n+=k.k[j]>k.k[j-1];
                std::fprintf(stderr,"   ribbe %d graad %d vakken %zu polen %zu (%.3f,%.3f,%.3f)-(%.3f,%.3f,%.3f)\n",id,k.g,n,k.p.size(),
                             k.p.front().x,k.p.front().y,k.p.front().z,k.p.back().x,k.p.back().y,k.p.back().z);
            }
        }
        per_vlak[vi]=m;
        static const char* analytisch[]={"plane","cylinder","cone","sphere","torus"};
        ++b.vlakken[v.analytisch?analytisch[v.analytisch->soort]:v.lap.gu?"bspline":v.straal?"cylinder":"plane"];
    }
    for (auto& m:per_vlak) b.m+=m;
    if (omgeving_gezet("WKERN_SCHUD_VLAKKEN"))
        for (std::size_t i=0;i<per_vlak.size();++i)
            std::fprintf(stderr,"vlak %zu %s %s %a %a\n",i,velden[i].lap.gu?"lap":velden[i].straal?"cilinder":"vlak",route[i],per_vlak[i].v,per_vlak[i].a);
    eis(b.m.v>0 && std::isfinite(b.m.v+b.m.a),"schil zonder positief volume");
    if (tijd) std::fprintf(stderr,"meting: kwadratuur %.3f s\n",sinds(t0));
    if (met_net) b.net=trianguleer(*this);
    if (tijd) std::fprintf(stderr,"meting: met net %.3f s\n",sinds(t0));
    return b;
}
// Eerste momenten van het lichaam (de integraal van x, y en z over de inhoud): dezelfde kwadratuur en
// dezelfde keuze per vlak als meet_en_trianguleer, met de flux x_k^2 / 2 n_k. Zwaartepunt = moment / inhoud.
P Lichaam::moment() const {
    toets();
    struct Terug { ~Terug() { moment_as=-1; } } terug;
    double uit[3]={0,0,0};
    for (int as=0;as<3;++as) {
        moment_as=as;
        for (auto& v:velden) {
            M m;
            try {
                if (v.volledig) m=volledig(v);
                else if (v.lap.gu && (!binnenknopen(v.lap.ku).empty() || !binnenknopen(v.lap.kv).empty())) {
                    struct Grens { Grens() { rand_werk=0; rand_grens=2000; } ~Grens() { rand_grens=-1; } };
                    bool gelukt=false;
                    const std::size_t nu=binnenknopen(v.lap.ku).size(),nv=binnenknopen(v.lap.kv).size();
                    if (std::max(nu,nv)>=12 && std::min(nu,nv)<=2) {
                        try { m=begrensd_stroken(*this,v); gelukt=true; }
                        catch (const NietOndersteund&) {}
                    }
                    if (!gelukt && rand_kruist_knoop(*this,v)) {
                        try { m=begrensd_knopen(*this,v); gelukt=true; }
                        catch (const NietOndersteund&) {}
                    }
                    if (!gelukt) {
                        Grens grens;
                        try { m=begrensd(*this,v); gelukt=true; }
                        catch (const NietOndersteund&) {}
                    }
                    if (!gelukt) m=begrensd_knopen(*this,v);
                } else m=begrensd(*this,v);
            } catch (const NietOndersteund& x) {
                if (omgeving_gezet("WKERN_KLOK")) {
                    std::fprintf(stderr,"moment %d: vlak %zu %s faalt: %s\n",as,std::size_t(&v-&velden[0]),
                                 v.lap.gu?"lap":v.straal?"cilinder":"vlak",x.what());
                    for (auto& l:v.lussen) for (int id:l) {
                        auto& k=ribben_kromme(*this,id);
                        std::size_t n=0;
                        for (std::size_t j=1;j<k.k.size();++j) n+=k.k[j]>k.k[j-1];
                        std::fprintf(stderr,"   ribbe %d graad %d vakken %zu polen %zu (%.6f,%.6f,%.6f)-(%.6f,%.6f,%.6f)\n",id,k.g,n,k.p.size(),
                                     k.p.front().x,k.p.front().y,k.p.front().z,k.p.back().x,k.p.back().y,k.p.back().z);
                    }
                }
                if (!lus_is_rand(*this,v)) throw;
                m=volledig(v);
            }
            uit[as]+=m.v;
        }
    }
    return {uit[0],uit[1],uit[2]};
}
}
