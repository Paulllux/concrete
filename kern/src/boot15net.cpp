// Net van een vlak in zijn parametergebied: gaten openknippen, oren afknippen en Lawson-flips.
#include "boot15net.h"
#include <unordered_map>

namespace wkern::boot15 {
namespace {
using vrij11::eis;
using Rij=std::vector<Id>;
using Dragerfunctie=std::function<vrij11::Jet(double,double)>;
Id volg(Id i) { return i%3==2 ? i-2 : i+1; }

// Lokale nummers in het parametergebied. De oriëntatie van iedere
// driehoek is daar positief, ook langs een naad of een pool.
struct Kaart {
    std::vector<Knoop> p;
    Rij d; // drievoud (a,b,c) op posities i,i+1,i+2
    double eps;
    double uu=1,uv=0,vv=1;

    // Vaste metriek per vlak uit de eerste fundamentaalvorm. De ene
    // parameter kan een hele scheepslengte doorlopen waar de andere
    // slechts de dikte van een afronding opspant.
    void metriek(const Dragerfunctie& vlak) {
        uu=vv=0;
        for (auto k:p) {
            const auto j=vlak(k.u,k.v);
            uu+=dot(j.du,j.du); uv+=dot(j.du,j.dv); vv+=dot(j.dv,j.dv);
        }
        eis(uu*vv>uv*uv,"singuliere metriek bij netbouw");
    }

    double zijde(Id a,Id b,Id c) const {
        return (p[b].u-p[a].u)*(p[c].v-p[a].v)-(p[b].v-p[a].v)*(p[c].u-p[a].u);
    }

    // Knip een gat open van zijn meest rechtse punt naar een zichtbare
    // knoop. Alle gaten verder naar rechts zitten dan al in de buitenlus.
    void brug(Rij& lus,const Rij& gat) const {
        const Id h=gat.front();
        const auto n=lus.size();
        std::size_t k=n;
        double kort=1e300;
        for (std::size_t i=0;i<n;++i) {
            const Id a=lus[(i+n-1)%n],b=lus[i],c=lus[(i+1)%n];
            if (p[b].u<=p[h].u) continue;
            const double x=p[b].u-p[h].u,y=p[b].v-p[h].v,r=x*x+y*y;
            if (r>=kort) continue;
            // Welke sector, als er al een brug uit b vertrekt?
            const auto links=zijde(a,b,h),rechts=zijde(b,c,h);
            if ((zijde(a,b,c)>0 ? std::min(links,rechts):std::max(links,rechts))<=eps) continue;
            bool vrij=true;
            for (std::size_t j=0;j<n && vrij;++j) {
                const Id u=lus[j],v=lus[(j+1)%n];
                if (u==b || v==b) continue;
                if (std::max(p[u].u,p[v].u)<p[h].u || std::min(p[u].u,p[v].u)>p[b].u) continue;
                auto apart=[&](double s,double t) { return (s>eps && t>eps) || (s<-eps && t<-eps); };
                vrij=apart(zijde(h,b,u),zijde(h,b,v)) || apart(zijde(u,v,h),zijde(u,v,b));
            }
            if (vrij) { k=i; kort=r; }
        }
        eis(k<n,"geen vrije brug naar gat in parametergebied");
        Rij pad=gat;
        pad.push_back(h);
        pad.push_back(lus[k]);
        lus.insert(lus.begin()+k+1,pad.begin(),pad.end());
    }

    void begin(std::vector<std::vector<Knoop>>& lussen,bool keer) {
        Rij lus;
        std::vector<Rij> gaten;
        double u0=1e300,v0=u0,u1=-u0,v1=u1;
        for (auto& l:lussen) {
            eis(l.size()>=3,"te korte lus in parametergebied");
            if (keer) std::reverse(l.begin(),l.end());
            Rij r;
            for (auto q:l) {
                u0=std::min(u0,q.u); u1=std::max(u1,q.u);
                v0=std::min(v0,q.v); v1=std::max(v1,q.v);
                r.push_back(Id(p.size()));
                p.push_back(q);
            }
            double som=0;
            for (std::size_t i=2;i<r.size();++i) som+=zijde(r[0],r[i-1],r[i]);
            if (som>0) {
                eis(lus.empty(),"meerdere buitenlussen in parametergebied");
                lus=std::move(r);
            } else {
                auto rechts=std::max_element(r.begin(),r.end(),[&](Id a,Id b){return p[a].u<p[b].u;});
                std::rotate(r.begin(),rechts,r.end());
                gaten.push_back(std::move(r));
            }
        }
        eis(!lus.empty(),"geen buitenlus in parametergebied");
        eps=1e-14*(u1-u0)*(v1-v0);
        std::stable_sort(gaten.begin(),gaten.end(),[&](const Rij& a,const Rij& b){return p[a[0]].u>p[b[0]].u;});
        for (const auto& g:gaten) brug(lus,g);

        // Een oor mag ook op zijn diagonaal geen andere knoop bevatten.
        // Zo blijven alle monsters op rechte randen behouden.
        for (std::size_t i=0,pogingen=0; lus.size()>=3; ) {
            const auto n=lus.size();
            eis(pogingen++<n,"geen oor in parametergebied");
            i%=n;
            const Id a=lus[(i+n-1)%n],b=lus[i],c=lus[(i+1)%n];
            bool oor=zijde(a,b,c)>eps;
            if (oor) for (Id x:lus) {
                if (x==a || x==b || x==c) continue;
                if (zijde(a,b,x)>=-eps && zijde(b,c,x)>=-eps && zijde(c,a,x)>=-eps) {
                    oor=false; break;
                }
            }
            if (oor) {
                d.insert(d.end(),{a,b,c});
                lus.erase(lus.begin()+i);
                pogingen=0;
            } else ++i;
        }
    }

    // Een halve zijde wijst naar haar tegenhanger, behalve aan de rand.
    Rij buren() const {
        Rij over(d.size(),geen);
        std::unordered_map<std::uint64_t,Id> kant;
        kant.reserve(d.size());
        for (Id i=0;i<d.size();++i) {
            Id a=d[i],b=d[volg(i)];
            eis(kant.emplace((std::uint64_t(a)<<32)|b,i).second,"dubbele zijde in parametergebied");
            auto j=kant.find((std::uint64_t(b)<<32)|a);
            if (j!=kant.end()) { over[i]=j->second; over[j->second]=i; }
        }
        return over;
    }

    // Lawson-flips van vrije diagonalen. De som van de cotangenten van
    // de overstaande hoeken is negatief bij schending van Delaunay.
    void verbeter(Rij& over) {
        Rij werk;
        for (Id i=0;i<d.size();++i) if (over[i]<i) werk.push_back(i);
        auto verbind=[&](Id i,Id j) {
            over[i]=j;
            if (j!=geen) { over[j]=i; werk.push_back(i); }
        };
        auto product=[&](Id a,Id b,Id c) {
            const double x=p[a].u-p[c].u,y=p[a].v-p[c].v;
            return (x*uu+y*uv)*(p[b].u-p[c].u)+(x*uv+y*vv)*(p[b].v-p[c].v);
        };
        std::size_t stappen=0;
        while (!werk.empty()) {
            eis(++stappen<200*d.size(),"diagonalen in parametergebied stabiliseren niet");
            const Id i=werk.back(),j=over[i];
            werk.pop_back();
            if (j==geen) continue;
            const Id k=volg(i),l=volg(k),m=volg(j),n=volg(m);
            const Id a=d[i],b=d[j],c=d[l],f=d[n];
            if (zijde(c,f,b)<=eps || zijde(f,c,a)<=eps) continue;
            const double s=product(a,b,c)*zijde(b,a,f),t=product(a,b,f)*zijde(a,b,c);
            if (s+t>=-1e-11*(std::abs(s)+std::abs(t))) continue;
            const Id g=over[k],h=over[l],r=over[m],z=over[n];
            d[i]=c; d[k]=f; d[l]=b;
            d[j]=f; d[m]=c; d[n]=a;
            verbind(k,z); verbind(l,g); verbind(m,h); verbind(n,r);
        }
    }

    // Splits een gebogen diagonaal tegelijk in beide driehoeken. Het
    // midden in (u,v) hoeft niet het midden van de koorde te benaderen.
    void verfijn(vrij11::Bouw& b,const Dragerfunctie& vlak,double tol,Rij& over) {
        auto xyz=[&](Id i) {
            const auto& q=b.net.monsters.at(p[i].id);
            return P{q[0],q[1],q[2]}/1000.;
        };
        for (int ronde=0;;++ronde) {
            eis(ronde<32 && d.size()<1500000,"onvoldoende convergentie bij verfijning van een vlak");
            Rij mid(d.size(),geen),nieuw;
            for (Id i=0;i<d.size();++i) if (over[i]<i) {
                const Id a=d[i],c=d[volg(i)];
                const double u=(p[a].u+p[c].u)/2,v=(p[a].v+p[c].v)/2;
                const P x=vlak(u,v).p,r=x-xyz(a),s=xyz(c)-xyz(a);
                const double t=dot(s,s)>0 ? std::clamp(dot(r,s)/dot(s,s),0.,1.) : 0.;
                if (norm(r-s*t)<=tol) continue;
                mid[i]=mid[over[i]]=Id(p.size());
                p.push_back({u,v,b.punt(x)});
            }
            for (Id i=0;i<d.size();i+=3) {
                Id j=i;
                if (mid[i]==geen && mid[i+1]==geen && mid[i+2]==geen) {
                    const Id a=d[i],c=d[i+1],e=d[i+2];
                    const double u=(p[a].u+p[c].u+p[e].u)/3,v=(p[a].v+p[c].v+p[e].v)/3;
                    const P x=vlak(u,v).p,n=kruis(xyz(c)-xyz(a),xyz(e)-xyz(a));
                    if (std::abs(dot(n,x-xyz(a)))<=tol*norm(n)) nieuw.insert(nieuw.end(),{a,c,e});
                    else {
                        const Id m=Id(p.size());
                        p.push_back({u,v,b.punt(x)});
                        nieuw.insert(nieuw.end(),{a,c,m,c,e,m,e,a,m});
                    }
                    continue;
                }
                if (mid[i]==geen || mid[i+1]==geen || mid[i+2]==geen)
                    while (mid[j]==geen || mid[volg(volg(j))]!=geen) j=volg(j);
                const Id k=volg(j),l=volg(k),a=d[j],c=d[k],e=d[l],x=mid[j],y=mid[k],z=mid[l];
                if (y==geen) nieuw.insert(nieuw.end(),{a,x,e,x,c,e});
                else if (z==geen) {
                    nieuw.insert(nieuw.end(),{x,c,y});
                    if (norm(xyz(a)-xyz(y))<norm(xyz(x)-xyz(e))) nieuw.insert(nieuw.end(),{a,x,y,a,y,e});
                    else nieuw.insert(nieuw.end(),{a,x,e,x,y,e});
                } else nieuw.insert(nieuw.end(),{a,x,z,x,c,y,z,y,e,x,y,z});
            }
            if (nieuw.size()==d.size()) return;
            d.swap(nieuw);
            over=buren();
            verbeter(over);
        }
    }
};
}

void maas(vrij11::Bouw& b,std::vector<std::vector<Knoop>> lussen,bool keer,
          const Dragerfunctie& vlak,double tolerantie) {
    Kaart k;
    k.begin(lussen,keer);
    if (tolerantie>0) k.metriek(vlak);
    auto over=k.buren();
    k.verbeter(over);
    if (tolerantie>0) k.verfijn(b,vlak,tolerantie,over);
    for (Id i=0;i<k.d.size();i+=3) {
        const Id a=k.p[k.d[i]].id,c=k.p[k.d[i+1]].id,e=k.p[k.d[i+2]].id;
        if (keer) b.driehoek(a,e,c);
        else b.driehoek(a,c,e);
    }
}
}
