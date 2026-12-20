// Allplan-pariteit: vragen aan een lichaam (dichtste punt, straal, ribben kiezen, grenzen, normaal,
// botsen). Het net van de weergave wijst het vlak of de ribbe aan; het antwoord komt van de exacte
// drager (Newton op het vlak of de kromme), niet van het net.
#include "concrete_pariteit.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace concrete {
using namespace pariteit;
namespace {
using wkern::vrij11::Jet;
constexpr double oneindig=std::numeric_limits<double>::infinity();

double maat_van(const Weergave& w) {
    if (w.punten.empty()) return 1;
    float lo[3]={w.punten[0],w.punten[1],w.punten[2]},hi[3]={lo[0],lo[1],lo[2]};
    for (std::size_t i=0;i<w.punten.size();i+=3) for (int k=0;k<3;++k) {
        lo[k]=std::min(lo[k],w.punten[i+std::size_t(k)]); hi[k]=std::max(hi[k],w.punten[i+std::size_t(k)]);
    }
    return std::max(1e-9,lengte(P{double(hi[0]-lo[0]),double(hi[1]-lo[1]),double(hi[2]-lo[2])}));
}
// Het net van een lichaam op een koorde van 1e-4 van zijn grootte (eerst grof om de grootte te kennen).
Weergave fijn_net(const Lichaam& l) {
    const double m=maat_van(l.weergave(0.5));
    return l.weergave(std::max(1e-6,2e-4*m));
}
P hoek(const Weergave& w,std::uint32_t i) { return {w.punten[3*i],w.punten[3*i+1],w.punten[3*i+2]}; }

// Dichtste punt op een driehoek (Ericson).
P op_driehoek(P p,P a,P b,P c) {
    const P ab=min(b,a),ac=min(c,a),ap=min(p,a);
    const double d1=inp(ab,ap),d2=inp(ac,ap);
    if (d1<=0 && d2<=0) return a;
    const P bp=min(p,b);
    const double d3=inp(ab,bp),d4=inp(ac,bp);
    if (d3>=0 && d4<=d3) return b;
    const double vc=d1*d4-d3*d2;
    if (vc<=0 && d1>=0 && d3<=0) return plus(a,maal(ab,d1/(d1-d3)));
    const P cpp=min(p,c);
    const double d5=inp(ab,cpp),d6=inp(ac,cpp);
    if (d6>=0 && d5<=d6) return c;
    const double vb=d5*d2-d1*d6;
    if (vb<=0 && d2>=0 && d6<=0) return plus(a,maal(ac,d2/(d2-d6)));
    const double va=d3*d6-d5*d4;
    if (va<=0 && (d4-d3)>=0 && (d5-d6)>=0) return plus(b,maal(min(c,b),(d4-d3)/((d4-d3)+(d5-d6))));
    const double den=1/(va+vb+vc);
    return plus(a,plus(maal(ab,vb*den),maal(ac,vc*den)));
}

// De drager van een vlak: evaluatie, voetpunt, normaal (naar buiten).
struct Drager {
    const nurbs::Veld& v;
    nurbs::Kaart k;
    Drager(const nurbs::Veld& veld,P anker):v(veld),k(veld,np(anker)) {}
    bool lap() const { return v.lap.gu>0; }
    Jet op(double a,double b) const { return k.oppervlak(a,b); }
    P normaal(double a,double b) const {
        const Jet j=op(a,b);
        P n=cp(wkern::vrij11::kruis(j.du,j.dv));
        if (v.om) n=maal(n,-1);
        const double l=lengte(n);
        return l>0?maal(n,1/l):n;
    }
    // Parameters van het punt het dichtst bij q, vanaf een begin dicht bij m.
    std::array<double,2> voet(P q,P m) const {
        double a=0,b=0;
        if (!lap()) { const NP x=k.uv(np(m)); a=x.x; b=x.y; }
        else {
            double best=oneindig;
            for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                const double d=lengte(min(cp(op(i/16.,j/16.).p),m));
                if (d<best) { best=d; a=i/16.; b=j/16.; }
            }
        }
        for (P doel:{m,q}) for (int it=0;it<60;++it) {
            const Jet j=op(a,b);
            const P r=min(doel,cp(j.p)),du=cp(j.du),dv=cp(j.dv);
            const double A=inp(du,du),B=inp(du,dv),C=inp(dv,dv),x=inp(du,r),y=inp(dv,r);
            const double det=A*C-B*B;
            if (!(std::abs(det)>1e-300)) break;
            double da=(C*x-B*y)/det,db=(A*y-B*x)/det;
            double na=a+da,nb=b+db;
            if (lap()) { na=std::clamp(na,0.,1.); nb=std::clamp(nb,0.,1.); }
            const bool klaar=std::abs(na-a)<1e-16 && std::abs(nb-b)<1e-16;
            a=na; b=nb;
            if (klaar) break;
        }
        return {a,b};
    }
};

// Kleinste afstand van q tot een driehoek van vlak f in het net.
struct NetVlak { std::uint32_t eerste,aantal; };
double tot_vlak(const Weergave& w,const Weergave::Vlak& f,P q,P* beste=nullptr) {
    double d=oneindig;
    for (std::uint32_t t=f.eerste;t<f.eerste+f.aantal;++t) {
        const P x=op_driehoek(q,hoek(w,w.driehoeken[3*t]),hoek(w,w.driehoeken[3*t+1]),hoek(w,w.driehoeken[3*t+2]));
        const double e=lengte(min(x,q));
        if (e<d) { d=e; if (beste) *beste=x; }
    }
    return d;
}
// Parameter van het punt van k het dichtst bij q (bemonsterd, dan gulden snede rond het beste monster).
template<class F> double minimaliseer(const nurbs::Kromme& k,F kost) {
    const int N=128;
    int bi=0;
    double bk=oneindig;
    for (int i=0;i<=N;++i) { const double c=kost(k(double(i)/N)); if (c<bk) { bk=c; bi=i; } }
    double a=std::max(0.,double(bi-1)/N),b=std::min(1.,double(bi+1)/N);
    const double g=(std::sqrt(5.)-1)/2;
    double x1=b-g*(b-a),x2=a+g*(b-a),f1=kost(k(x1)),f2=kost(k(x2));
    for (int it=0;it<200 && b-a>1e-16;++it) {
        if (f1<f2) { b=x2; x2=x1; f2=f1; x1=b-g*(b-a); f1=kost(k(x1)); }
        else { a=x1; x1=x2; f1=f2; x2=a+g*(b-a); f2=kost(k(x2)); }
    }
    double t=(a+b)/2;
    if (kost(k(0.))<=kost(k(t))) t=0;
    if (kost(k(1.))<kost(k(t))) t=1;
    return t;
}
} // namespace

Voetpunt dichtste_punt(const Lichaam& l,P q) {
    eis(!l.leeg(),"dichtste punt: leeg lichaam");
    return vang("dichtste punt",[&]{
        const auto& g=vorm(l,"dichtste punt");
        const Weergave w=fijn_net(l);
        const double schaal=maat_van(w),koorde=2e-4*schaal;
        // Afstand tot het net per vlak; de vlakken binnen de beste + een marge zijn kandidaten.
        std::vector<double> dv(w.vlakken.size());
        std::vector<P> mv(w.vlakken.size());
        double dm=oneindig;
        for (std::size_t i=0;i<w.vlakken.size();++i) { dv[i]=tot_vlak(w,w.vlakken[i],q,&mv[i]); dm=std::min(dm,dv[i]); }
        Voetpunt beste;
        beste.afstand=oneindig;
        auto neem=[&](P x,int vlak) {
            const double d=lengte(min(x,q));
            if (d<beste.afstand) { beste.afstand=d; beste.punt=x; beste.vlak=vlak; }
        };
        for (std::size_t i=0;i<w.vlakken.size();++i) {
            if (dv[i]>dm+4*koorde) continue;
            const auto& f=w.vlakken[i];
            const Drager d(g.velden[std::size_t(f.id)],f.binnen);
            const auto ab=d.voet(q,mv[i]);
            const P x=cp(d.op(ab[0],ab[1]).p);
            // Het voetpunt telt als het binnen het (getrimde) vlak ligt: dicht bij zijn net.
            if (tot_vlak(w,f,x)<=2*koorde) neem(x,f.id);
            // De ribben van het vlak: het dichtste punt op elke kromme.
            for (auto& lus:g.velden[std::size_t(f.id)].lussen) for (int id:lus) {
                const auto& k=g.ribben[std::size_t(std::abs(id)-1)].kromme;
                const double t=minimaliseer(k,[&](NP p){ return wkern::vrij11::norm(p-np(q)); });
                neem(cp(k(t)),f.id);
            }
        }
        return beste;
    });
}

P normaal(const Lichaam& l,P q) {
    const auto v=dichtste_punt(l,q);
    return vang("normaal",[&]{
        const auto& g=vorm(l,"normaal");
        const Drager d(g.velden[std::size_t(v.vlak)],v.punt);
        const auto ab=d.voet(v.punt,v.punt);
        return d.normaal(ab[0],ab[1]);
    });
}

Treffer straal(const Lichaam& l,P o,P r,bool negatief_eerst) {
    eis(!l.leeg(),"straal: leeg lichaam");
    const P d=eenheid(r,"straal");
    return vang("straal",[&]{
        const auto& g=vorm(l,"straal");
        const Weergave w=fijn_net(l);
        const auto per=w.vlak_per_driehoek();
        // Alle snijpunten met het net (Möller-Trumbore), dan verfijnd op de drager.
        struct Kand { double t; int vlak; };
        std::vector<Kand> k;
        for (std::size_t t=0;t<per.size();++t) {
            const P a=hoek(w,w.driehoeken[3*t]),b=hoek(w,w.driehoeken[3*t+1]),c=hoek(w,w.driehoeken[3*t+2]);
            const P e1=min(b,a),e2=min(c,a),p=uitp(d,e2);
            const double det=inp(e1,p);
            if (std::abs(det)<1e-30) continue;
            const P s=min(o,a);
            const double u=inp(s,p)/det;
            if (u<-1e-9 || u>1+1e-9) continue;
            const P qv=uitp(s,e1);
            const double v=inp(d,qv)/det;
            if (v<-1e-9 || u+v>1+1e-9) continue;
            k.push_back({inp(e2,qv)/det,per[t]});
        }
        Treffer uit;
        auto kies=[&](bool negatief) {
            const Kand* b=nullptr;
            for (auto& x:k) if (negatief?x.t<=0:x.t>=0) if (!b || std::abs(x.t)<std::abs(b->t)) b=&x;
            if (!b) return false;
            const P m=plus(o,maal(d,b->t));
            const Drager dr(g.velden[std::size_t(b->vlak)],m);
            auto ab=dr.voet(m,m);
            double a=ab[0],bb=ab[1],t=b->t;
            // Newton op S(a, b) = o + t d.
            for (int it=0;it<60;++it) {
                const Jet j=dr.op(a,bb);
                const P f=min(cp(j.p),plus(o,maal(d,t))),du=cp(j.du),dv=cp(j.dv),md=maal(d,-1);
                // Los [du dv -d] x = -f op (Cramer).
                const double D=inp(du,uitp(dv,md));
                if (!(std::abs(D)>1e-300)) break;
                const P mf=maal(f,-1);
                const double xa=inp(mf,uitp(dv,md))/D,xb=inp(du,uitp(mf,md))/D,xt=inp(du,uitp(dv,mf))/D;
                a+=xa; bb+=xb; t+=xt;
                if (dr.lap()) { a=std::clamp(a,0.,1.); bb=std::clamp(bb,0.,1.); }
                if (std::abs(xa)+std::abs(xb)<1e-16 && std::abs(xt)<1e-15*(1+std::abs(t))) break;
            }
            uit.raak=true; uit.t=t; uit.vlak=b->vlak;
            uit.punt=cp(dr.op(a,bb).p);
            uit.normaal=dr.normaal(a,bb);
            return true;
        };
        if (!kies(negatief_eerst)) kies(!negatief_eerst);
        return uit;
    });
}

std::vector<RibbeKeuze> kies_ribben(const Lichaam& l,P o,P r,double zoekstraal) {
    eis(!l.leeg(),"ribben kiezen: leeg lichaam");
    eis(zoekstraal>=0,"ribben kiezen: zoekstraal negatief");
    const P d=eenheid(r,"ribben kiezen");
    return vang("ribben kiezen",[&]{
        const auto& g=vorm(l,"ribben kiezen");
        auto tot_lijn=[&](NP p){ const P x=min(cp(p),o); return lengte(min(x,maal(d,inp(x,d)))); };
        std::vector<RibbeKeuze> uit;
        for (std::size_t i=0;i<g.ribben.size();++i) {
            const auto& k=g.ribben[i].kromme;
            const double t=minimaliseer(k,tot_lijn);
            const double a=tot_lijn(k(t));
            if (a<=zoekstraal) uit.push_back({int(i),a,cp(k(t))});
        }
        std::stable_sort(uit.begin(),uit.end(),[](const RibbeKeuze& a,const RibbeKeuze& b){ return a.afstand<b.afstand; });
        return uit;
    });
}

std::vector<HoekKeuze> kies_hoekpunten(const Lichaam& l,P o,P r,double zoekstraal) {
    eis(!l.leeg(),"hoekpunten kiezen: leeg lichaam");
    const P d=eenheid(r,"hoekpunten kiezen");
    const auto& g=vorm(l,"hoekpunten kiezen");
    std::vector<HoekKeuze> uit;
    for (std::size_t i=0;i<g.punten.size();++i) {
        const P x=min(cp(g.punten[i]),o);
        const double a=lengte(min(x,maal(d,inp(x,d))));
        if (a<=zoekstraal) uit.push_back({int(i),a,cp(g.punten[i])});
    }
    std::stable_sort(uit.begin(),uit.end(),[](const HoekKeuze& a,const HoekKeuze& b){ return a.afstand<b.afstand; });
    return uit;
}

int ligging(const Lichaam& l,P q,double tol) {
    eis(!l.leeg() && !is_open(l),"ligging: geen gesloten lichaam");
    const auto v=dichtste_punt(l,q);
    if (v.afstand<=tol) return 0;
    // Binnen of buiten: de buitennormaal in het dichtste punt wijst van q weg als q binnen ligt.
    const P n=normaal(l,v.punt);
    return inp(n,min(q,v.punt))<0?-1:1;
}

Doos grenzen(const Lichaam& l,P ex,P ey,P ez) {
    eis(!l.leeg(),"grenzen: leeg lichaam");
    for (P e:{ex,ey,ez}) eis(std::abs(lengte(e)-1)<1e-12,"grenzen: assen geen eenheden");
    eis(std::abs(inp(ex,ey))<1e-12 && std::abs(inp(ey,ez))<1e-12 && std::abs(inp(ez,ex))<1e-12,"grenzen: assen niet loodrecht");
    return vang("grenzen",[&]{
        const auto& g=vorm(l,"grenzen");
        const Weergave w=fijn_net(l);
        const double koorde=2e-4*maat_van(w);
        const P as[3]={ex,ey,ez};
        double lo[3],hi[3];
        for (int k=0;k<3;++k) { lo[k]=oneindig; hi[k]=-oneindig; }
        auto neem=[&](P x) { for (int k=0;k<3;++k) { const double c=inp(x,as[k]); lo[k]=std::min(lo[k],c); hi[k]=std::max(hi[k],c); } };
        for (auto& p:g.punten) neem(cp(p));
        // Ribben: het uiterste langs elke as (en tegen elke as in) op de kromme.
        for (auto& e:g.ribben) for (int k=0;k<3;++k) for (double s:{1.,-1.}) {
            const P a=maal(as[k],s);
            neem(cp(e.kromme(minimaliseer(e.kromme,[&](NP p){ return -inp(cp(p),a); }))));
        }
        // Binnen een vlak: waar de normaal langs de as staat (Newton op e.du = e.dv = 0), alleen gekromde lappen.
        for (auto& f:w.vlakken) {
            const auto& v=g.velden[std::size_t(f.id)];
            if (!v.lap.gu) continue;
            if (v.analytisch && (v.analytisch->soort==1 || v.analytisch->soort==2)) continue; // regelvlak: rand
            const Drager dr(v,f.binnen);
            for (int k=0;k<3;++k) for (double s:{1.,-1.}) {
                const P a=maal(as[k],s);
                double ba=0,bb=0,bw=-oneindig;
                for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                    const double c=inp(cp(dr.op(i/16.,j/16.).p),a);
                    if (c>bw) { bw=c; ba=i/16.; bb=j/16.; }
                }
                double x=ba,y=bb;
                bool ok=false;
                for (int it=0;it<60;++it) {
                    const Jet j=dr.op(x,y);
                    const double F1=inp(cp(j.du),a),F2=inp(cp(j.dv),a);
                    const double h=1e-7;
                    const Jet jx=dr.op(std::min(1.,x+h),y),jy=dr.op(x,std::min(1.,y+h));
                    const double hx=std::min(1.,x+h)-x,hy=std::min(1.,y+h)-y;
                    if (!(hx>0 && hy>0)) break;
                    const double A=(inp(cp(jx.du),a)-F1)/hx,B=(inp(cp(jy.du),a)-F1)/hy;
                    const double C=(inp(cp(jx.dv),a)-F2)/hx,D=(inp(cp(jy.dv),a)-F2)/hy;
                    const double det=A*D-B*C;
                    if (!(std::abs(det)>1e-300)) break;
                    const double dx=(D*F1-B*F2)/det,dy=(A*F2-C*F1)/det;
                    x=std::clamp(x-dx,0.,1.); y=std::clamp(y-dy,0.,1.);
                    if (std::abs(dx)+std::abs(dy)<1e-15) { ok=true; break; }
                }
                if (!ok) continue;
                const P p=cp(dr.op(x,y).p);
                // Alleen een uiterste binnen het getrimde vlak (dicht bij zijn net).
                if (tot_vlak(w,f,p)<=2*koorde) neem(p);
            }
        }
        Doos d;
        d.laag={lo[0],lo[1],lo[2]};
        d.hoog={hi[0],hi[1],hi[2]};
        return d;
    });
}
Doos grenzen(const Lichaam& l) { return grenzen(l,{1,0,0},{0,1,0},{0,0,1}); }

bool botsen(const Lichaam& a,const Lichaam& b) {
    eis(!a.leeg() && !b.leeg(),"botsen: leeg lichaam");
    eis(!is_open(a) && !is_open(b),"botsen: open vlakkenlichaam");
    const Doos da=grenzen(a),db=grenzen(b);
    const double schaal=std::max(lengte(min(da.hoog,da.laag)),lengte(min(db.hoog,db.laag)));
    const double tol=1e-9*schaal;
    if (da.laag.x>=db.hoog.x-tol || db.laag.x>=da.hoog.x-tol || da.laag.y>=db.hoog.y-tol || db.laag.y>=da.hoog.y-tol ||
        da.laag.z>=db.hoog.z-tol || db.laag.z>=da.hoog.z-tol) return false;
    // De doorsnede (exacte kern of algemene boolean): een inhoud groter dan nul is een botsing.
    try {
        const Lichaam c=a.doorsnede(b);
        return c.massa().volume>1e-12*schaal*schaal*schaal;
    } catch (const Fout& f) {
        const std::string r=f.what();
        if (r.find("leeg")!=std::string::npos || r.find("geen vrije schil")!=std::string::npos) return false;
    }
    // De doorsnede weigerde (samenvallende vlakken bij raken langs een vlak, of een snijlijn die de
    // boolean niet volgt): een punt van de ene rand dat duidelijk binnen de andere ligt, is een botsing;
    // punten op de andere rand (raken) niet.
    for (int s=0;s<2;++s) {
        const Lichaam& x=s?b:a;
        const Lichaam& y=s?a:b;
        const Weergave w=x.weergave(1e-3*schaal);
        for (std::size_t t=0;t+2<w.driehoeken.size();t+=3) {
            const P m=maal(plus(hoek(w,w.driehoeken[t]),plus(hoek(w,w.driehoeken[t+1]),hoek(w,w.driehoeken[t+2]))),1./3);
            const Treffer h=straal(y,m,{0.5773502691896258,0.5773502691896258,0.5773502691896258});
            const auto v=dichtste_punt(y,m);
            if (v.afstand<=1e-6*schaal) continue;
            // Binnen: de eerste treffer langs de straal komt van binnen (de normaal wijst mee).
            if (h.raak && inp(h.normaal,P{1,1,1})>0) return true;
        }
    }
    return false;
}

bool snijden(const Lichaam& a,const Lichaam& b) {
    if (botsen(a,b)) return true;
    const Doos da=grenzen(a),db=grenzen(b);
    const double schaal=std::max(lengte(min(da.hoog,da.laag)),lengte(min(db.hoog,db.laag)));
    const double tol=1e-9*schaal;
    if (da.laag.x>db.hoog.x+tol || db.laag.x>da.hoog.x+tol || da.laag.y>db.hoog.y+tol || db.laag.y>da.hoog.y+tol ||
        da.laag.z>db.hoog.z+tol || db.laag.z>da.hoog.z+tol) return false;
    // Raken: de randen komen tot op tol bij elkaar. Begin bij de dichtste hoekpunten van de netten en
    // wissel dan tussen de dichtste punten op beide randen.
    const Weergave wa=a.weergave(1e-3*schaal),wb=b.weergave(1e-3*schaal);
    struct Paar { double d; P p; };
    std::vector<Paar> start;
    for (std::size_t i=0;i<wb.punten.size();i+=3) {
        const P q{wb.punten[i],wb.punten[i+1],wb.punten[i+2]};
        double d=oneindig;
        for (auto& f:wa.vlakken) d=std::min(d,tot_vlak(wa,f,q));
        start.push_back({d,q});
    }
    std::stable_sort(start.begin(),start.end(),[](const Paar& x,const Paar& y){ return x.d<y.d; });
    for (std::size_t s=0;s<start.size() && s<8;++s) {
        if (start[s].d>2e-3*schaal) break;
        P q=start[s].p;
        for (int it=0;it<30;++it) {
            const auto pa=dichtste_punt(a,q);
            const auto pb=dichtste_punt(b,pa.punt);
            if (lengte(min(pa.punt,pb.punt))<=tol) return true;
            if (lengte(min(pb.punt,q))<1e-15*schaal) break;
            q=pb.punt;
        }
    }
    return false;
}

} // namespace concrete
