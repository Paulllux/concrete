// Krommen en dragers van de tabel-B-rep: evaluatie (De Boor), afgeleiden en inversie.
#include "boot15geom.h"
#include "wis.h"

namespace wkern::boot15 {
namespace {
double kw(P p) { return dot(p,p); }
double terug(double t,double periode) {
    return periode ? t-std::floor(t) : std::clamp(t,0.,1.);
}
double nabij(double t,double ref,double periode) {
    return periode ? t+periode*std::round((ref-t)/periode) : t;
}

// Beginwaarden voor inversie. Elk niet-leeg knoopvak krijgt eigen monsters.
Rij roosteras(const Rij& k,int g) {
    Rij r;
    const int n=g==1 ? 2 : std::max(g,5);
    for (std::size_t i=g;i<k.size()-g-1;++i) {
        if (k[i+1]>k[i]) for (int j=0;j<n;++j)
            r.push_back(k[i]+(k[i+1]-k[i])*j/n);
    }
    r.push_back(1);
    return r;
}
}

P Kromme::punt(double t,P* afgeleide) const {
    if (soort==0) {
        if (afgeleide) *afgeleide=x;
        return o+x*t;
    }
    if (soort!=3) {
        const double c=wis::cos(t),s=wis::sin(t),r=soort==1?a:b;
        if (afgeleide) *afgeleide=y*(r*c)-x*(a*s);
        return o+x*(a*c)+y*(r*s);
    }
    // De Boor. Het laatste segment geeft ook de afgeleide.
    eis(g>=1 && g<=15 && t>=-1e-14 && t<=1+1e-14,"ongeldige splineparameter");
    t=std::clamp(t,0.,1.);
    const auto i=std::upper_bound(k.begin()+g,k.end()-g-1,t)-k.begin()-1;
    P d[16];
    for (int j=0;j<=g;++j) d[j]=p[i-g+j];
    for (int h=1;h<g;++h) for (int j=g;j>=h;--j) {
        const double l=k[i-g+j],u=k[i+1+j-h];
        d[j]=d[j-1]+(d[j]-d[j-1])*((t-l)/(u-l));
    }
    const P delta=(d[g]-d[g-1])/(k[i+1]-k[i]);
    if (afgeleide) *afgeleide=delta*g;
    return d[g-1]+delta*(t-k[i]);
}

double Kromme::parameter(P q) const {
    if (soort==0) return dot(q-o,x);
    if (soort==1) return wis::atan2(dot(q-o,y),dot(q-o,x));
    double t;
    if (soort==3) {
        const double links=kw(q-p.front()),rechts=kw(q-p.back());
        double best=std::min(links,rechts);
        t=links<rechts?0.:1.;
        if (best<=1e-24) return t;
        for (double s:roosteras(k,g)) {
            double r=kw(q-punt(s));
            if (r<best) { best=r; t=s; }
        }
    } else {
        t=wis::atan2(dot(q-o,y)/b,dot(q-o,x)/a);
    }
    for (int i=0;i<40;++i) {
        P d;
        const P r=punt(t,&d);
        const double h=kw(d)+(soort==2 ? dot(o-r,r-q) : 0.);
        eis(h>0,"singuliere kromme bij eindpunt");
        double s=t+dot(d,q-r)/h;
        if (soort==3) s=std::clamp(s,0.,1.);
        // Bij korte randen springt de parameter door afronding soms
        // nog enkele ulps van de 3D-positie heen en weer.
        if (kw(d)*(s-t)*(s-t)<1e-24 || s==t) return s;
        t=s;
    }
    throw NietOndersteund("eindpunt op randkromme convergeert niet");
}

Jet Drager::eval(UV uv) const {
    const auto [u,v]=uv;
    if (soort==1) return {o+x*u+y*v,x,y};
    if (soort==6) return lap(terug(u,periode.u),terug(v,periode.v));
    if (soort==7) {
        P d;
        P q=basis.punt(terug(u,periode.u),&d);
        return {q+z*v,d,z};
    }
    // Profiel van de omwenteling in (straal, hoogte).
    double r=a,h=v,dr=0,dh=1;
    if (soort==3) {
        dr=wis::tan(b);
        r+=v*dr;
    } else if (soort==4 || soort==5) {
        const double straal=soort==5?a:b;
        dh=straal*wis::cos(v);
        h=straal*wis::sin(v);
        dr=-h;
        r=(soort==5?0.:a)+dh;
    }
    const double c=wis::cos(u),s=wis::sin(u);
    const P radiaal=x*c+y*s;
    return {o+radiaal*r+z*h,(y*c-x*s)*r,radiaal*dr+z*dh};
}

void Drager::start() {
    rooster.clear();
    if (soort==6) {
        const Rij ru=roosteras(lap.ku,lap.gu),rv=roosteras(lap.kv,lap.gv);
        rooster.reserve(ru.size()*rv.size());
        for (double u:ru) for (double v:rv)
            rooster.push_back({{u,v},lap(u,v).p});
    } else if (soort==7) {
        for (double u:roosteras(basis.k,basis.g))
            rooster.push_back({{u,0},basis.punt(u)});
    }
}

UV Drager::zoek(P q,std::optional<UV> zaad) const {
    UV st;
    double fout=INFINITY;
    if (soort<=5) {
        const P d=q-o;
        const double xx=dot(x,d),yy=dot(y,d),h=dot(z,d);
        if (soort==1) {
            st={xx,yy};
            fout=std::abs(h);
        } else {
            const double rho=std::sqrt(xx*xx+yy*yy);
            st={wis::atan2(yy,xx),h};
            if (soort==4 || soort==5) {
                const double r=rho-(soort==4?a:0.);
                st.v=wis::atan2(h,r);
                fout=std::abs(std::sqrt(r*r+h*h)-(soort==4?b:a));
            } else {
                const double r=a+(soort==3?h*wis::tan(b):0.);
                eis(r>0,"voorbij kegeltop");
                fout=std::abs(rho-r);
            }
        }
    } else {
        // Los de twee raakcomponenten van de verplaatsing op. Een grens
        // begrenst de parameter, een naad laat de iteratie doorlopen.
        auto begrens=[&](UV w) {
            if (!periode.u) w.u=std::clamp(w.u,0.,1.);
            if (soort==6 && !periode.v) w.v=std::clamp(w.v,0.,1.);
            return w;
        };
        auto omkeer=[&](UV w,bool langs=false) {
            for (int i=0;i<48;++i) {
                const auto [r,u,v]=eval(w);
                const P d=q-r;
                const double uu=kw(u),vv=kw(v),uv=dot(u,v),det=uu*vv-uv*uv;
                const double du=dot(d,u),dv=dot(d,v);
                UV stap;
                if (det>1e-6*uu*vv) {
                    stap={(vv*du-uv*dv)/det,(uu*dv-uv*du)/det};
                } else if (det>1e-14*uu*vv) {
                    // Bij bijna evenwijdige raaklijnen vermijd je het verschil
                    // van twee bijna gelijke kwadraten met dubbele kruisproducten.
                    const P n=kruis(u,v);
                    stap={dot(kruis(d,v),n)/kw(n),dot(kruis(u,d),n)/kw(n)};
                } else if (uu>vv) {
                    stap.u=du/uu;
                } else if (vv>0) {
                    stap.v=dv/vv;
                } else break;
                stap.u=std::clamp(stap.u,-.25,.25);
                if (soort==6) stap.v=std::clamp(stap.v,-.25,.25);
                UV nieuw=begrens(w+stap);
                // In een bijna singuliere hoek kan afkappen de raakstap
                // bederven. Probeer dan ook de kleinste residuen langs de
                // zijden van het toegestane rechthoekje.
                if (langs && soort==6 && (nieuw.u!=w.u+stap.u || nieuw.v!=w.v+stap.v)) {
                    double kleinste=INFINITY;
                    auto probeer=[&](UV s) {
                        s=begrens(w+UV{std::clamp(s.u,-.25,.25),std::clamp(s.v,-.25,.25)});
                        const double m=kw(d-u*(s.u-w.u)-v*(s.v-w.v));
                        if (m<kleinste) { kleinste=m; nieuw=s; }
                    };
                    for (double t:{-.25,.25}) {
                        const UV h=begrens(w+UV{t,t})-w;
                        if (uu>0) probeer({(du-uv*h.v)/uu,h.v});
                        if (vv>0) probeer({h.u,(dv-uv*h.u)/vv});
                    }
                }
                const UV stap2=nieuw-w;
                if (kw(d)<1e-24 || kw(u*stap2.u+v*stap2.v)<1e-24) {
                    st=w;
                    fout=norm(d);
                    return true;
                }
                w=nieuw;
            }
            return false;
        };
        bool ok=zaad && omkeer(begrens(*zaad));
        if (!ok || fout>1e-4) {
            // Onafhankelijke tweede start, ook bij een lokaal minimum.
            UV begin;
            double kleinste=INFINITY;
            for (const auto& m:rooster) {
                const P d=q-m.second;
                const double v=soort==7?dot(z,d):0.;
                const double rest=kw(d-z*v);
                if (rest<kleinste) {
                    kleinste=rest;
                    begin=soort==7 ? UV{m.first.u,v} : m.first;
                }
            }
            const UV oud=st;
            const double grens=ok ? fout : INFINITY;
            if (!omkeer(begin) || fout>grens) { st=oud; fout=grens; }
            if (fout>.008 && !omkeer(begin,true))
                throw NietOndersteund("projectie op spline convergeert niet");
        }
    }
    if (zaad) st={nabij(st.u,zaad->u,periode.u),nabij(st.v,zaad->v,periode.v)};
    if (!(fout<=.008 && std::isfinite(st.u) && std::isfinite(st.v)))
        throw NietOndersteund("afstand rand tot drager "+std::to_string(fout)+
            " bij ("+std::to_string(st.u)+","+std::to_string(st.v)+")");
    return st;
}
}
