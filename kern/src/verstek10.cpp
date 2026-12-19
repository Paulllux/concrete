// Balk langs een veelhoekig pad met verstekken: toets op zelfdoorsnijding en maten.
#include "veeg10.h"

namespace wkern::veeg {
using namespace bew;
namespace {
using bew::Lus;
using Rij = std::vector<P>;
using Index = std::size_t;


// Verruim de omhullende dozen van de hartlijnen aan weerszijden met d.
// Bij een vlak pad volstaat de afstand in projectie op xy, want de
// z-intervallen overlappen altijd. Buren worden door het verstek gescheiden.
void tussenruimte(const Rij& pad, bool dicht, const R& d) {
    const Index n=pad.size()-1;
    for (Index i=0;i<n;++i) for (Index j=i+2;j<n;++j) {
        if (dicht && !i && j+1==n) continue;
        bool vrij=false;
        for (int k=0;k<3 && !vrij;++k) {
            auto apart=[&](Index a, Index b) {
                return std::max(pad[a][k],pad[a+1][k])+2*d < std::min(pad[b][k],pad[b+1][k]);
            };
            vrij=apart(i,j) || apart(j,i);
        }
        eis(vrij,"geen bewezen ruimte tussen niet-aanliggende takken");
    }
}

// Eenvoudige lussen in het yz-vlak. De determinant beslist ook aan
// welke kant een horizontale straal een ribbe kruist.
R det(const P& a, const P& b) { return a[1]*b[2]-a[2]*b[1]; }
int kant(const P& a, const P& b, const P& c) { return teken(det(b-a,c-a)); }
bool raakt(const P& a, const P& b, const P& c, const P& d) {
    for (int k : {1,2})
        if (std::max(a[k],b[k])<std::min(c[k],d[k]) || std::max(c[k],d[k])<std::min(a[k],b[k]))
            return false;
    return kant(a,b,c)*kant(a,b,d)<=0 && kant(c,d,a)*kant(c,d,b)<=0;
}
bool binnen(const Rij& p, const P& q) {
    bool in=false;
    for (Index i=0;i<p.size();++i) {
        auto &a=p[i], &b=p[(i+1)%p.size()];
        if ((a[2]>q[2])!=(b[2]>q[2]) && kant(a,b,q)==teken(b[2]-a[2])) in=!in;
    }
    return in;
}
void toets_lus(const Rij& p, const std::vector<Rij>& eerder) {
    const Index n=p.size();
    for (Index i=0;i<n;++i) {
        auto &a=p[i], &b=p[(i+1)%n];
        eis(kant(a,b,p[(i+2)%n])!=0,"ontaarde hoek in veegprofiel");
        for (Index j=i+2;j<n;++j)
            if (i || j+1<n) eis(!raakt(a,b,p[j],p[(j+1)%n]),"zelfsnijdend veegprofiel");
        for (auto& q : eerder) for (Index j=0;j<q.size();++j)
            eis(!raakt(a,b,q[j],q[(j+1)%q.size()]),"rakende lussen in veegprofiel");
    }
    for (Index i=0;i<eerder.size();++i)
        eis(!i ? binnen(eerder[i],p[0]) : !binnen(eerder[i],p[0]) && !binnen(p,eerder[i][0]),
            "gat buiten het profiel of geneste gaten");
}

void balk(const Recept& o, const Rij& u, const std::vector<R>& lengte, Model& m) {
    const auto& p=o.pad;
    const Index n=u.size();
    const bool dicht=p.front()==p.back();
    eis(o.hoek=="verstek" && u.front()==as(0),"veelhoek vereist verstek en beginrichting +x");
    // y wijst naar links ten opzichte van de looprichting. Een hoek α
    // verkort elk van zijn twee takken met y sin(α)/(1+cos(α)).
    std::vector<R> t(n+1);
    R grootste;
    for (Index i=0;i<n;++i) {
        eis(u[i][2]==0,"verstek van veelhoek buiten horizontaal pad");
        if (!i && !dicht) continue;
        auto& v=u[(i+n-1)%n];
        R deler=1+dot(v,u[i]);
        eis(deler>0,"omkering op verstekpad");
        t[i]=kruis(v,u[i])[2]/deler;
        if (abs(t[i])>grootste) grootste=abs(t[i]);
    }
    if (dicht) t[n]=t[0];
    std::vector<Rij> profiel;
    R oppervlak, moment, bereik;
    for (auto& lus : o.profiel) {
        eis(lus.straal==0 && lus.punten.size()>=3,"veelhoek verwacht als veegprofiel");
        Rij q;
        for (auto& punt : lus.punten) {
            P a=punt-p[0];
            eis(a[0]==0,"profiel niet in het beginvlak");
            if (abs(a[1])>bereik) bereik=abs(a[1]);
            q.push_back(a);
        }
        toets_lus(q,profiel);
        // Getekende driehoeken (0,a,b), zwaartepunt (a+b)/3.
        R A,M;
        for (Index j=0;j<q.size();++j) {
            auto &a=q[j], &b=q[(j+1)%q.size()];
            R deel=det(a,b)/2;
            A=A+deel;
            M=M+deel*(a[1]+b[1])/3;
        }
        eis(A!=0,"lege lus in veegprofiel");
        if ((A>0)!=profiel.empty()) {
            std::reverse(q.begin(),q.end());
            A=-A; M=-M;
        }
        oppervlak=oppervlak+A;
        moment=moment+M;
        profiel.push_back(std::move(q));
    }
    // Het verste hoekpunt ligt dwars op |y|, in langsrichting ten
    // hoogste |t y| voorbij het uiteinde van de hartlijn.
    tussenruimte(p,dicht,bereik*wortel(1+grootste*grootste));
    std::vector<Lus> begin,eind;
    for (Index i=0;i<n;++i) {
        R k=t[i]+t[i+1];
        m.inhoud=m.inhoud+oppervlak*lengte[i]-moment*k;
        for (auto& q : profiel) {
            Rij a,b;
            for (auto& punt : q) {
                const R& y=punt[1];
                // De beschikbare lengte is affien en bereikt haar
                // minimum op minstens één hoekpunt.
                eis(lengte[i]>k*y,"verstekvlakken kruisen in het profiel");
                P dwars=kruis(as(2),u[i])*y+as(2)*punt[2];
                a.push_back(p[i]+dwars+u[i]*(y*t[i]));
                b.push_back(p[i+1]+dwars-u[i]*(y*t[i+1]));
            }
            for (Index j=0;j<q.size();++j) {
                Index h=(j+1)%q.size();
                m.vlak({a[j],a[h],b[h],b[j]});
                m.opp=m.opp+norm(q[h]-q[j])*(lengte[i]-k*(q[j][1]+q[h][1])/2);
            }
            if (!dicht && i==0) begin.push_back(keer(veelhoek(a)));
            if (!dicht && i+1==n) eind.push_back(veelhoek(b));
        }
    }
    if (!dicht) {
        m.vlak(begin.front(),{begin.begin()+1,begin.end()});
        m.vlak(eind.front(),{eind.begin()+1,eind.end()});
        m.opp=m.opp+2*oppervlak;
    }
}

// De vier beschrijvenden per tak lopen door de hoofdassen van de
// twee ellipsen. Bij een ronde hoek eindigt alleen de binnenhelft op
// de ellips. De buitenhelften raken twee octanten van dezelfde bol.
void buis(const Recept& o, const Rij& u, const std::vector<R>& lengte, Model& m) {
    auto& p=o.pad;
    auto& lus=o.profiel.front();
    const R r=lus.straal;
    const Index n=u.size();
    const bool rond=o.hoek=="rond";
    eis(o.profiel.size()==1 && r>0 && lus.punten.size()==1 && lus.punten.front()==p.front(),
        "gecentreerde cirkelschijf vereist");
    eis((rond ? n==2 : o.hoek=="verstek") && p.front()!=p.back(),"open buis met verstek of één ronde hoek verwacht");
    R L;
    for (Index i=0;i<n;++i) {
        if (i) eis(dot(u[i-1],u[i])==0,"rechte hoek vereist voor buis");
        eis(lengte[i]>(int(i>0)+int(i+1<n))*r,"te korte tak voor buis");
        L=L+lengte[i];
    }
    tussenruimte(p,false,r*wortel(2));
    // De eerste momenten van de schijf en van haar omtrek zijn nul.
    m.inhoud=pi()*r*r*L;
    m.opp=2*pi()*r*(L+r);
    if (rond) {
        // Op hoogte z is de overlap een vierkant van zijde sqrt(r²-z²).
        // Per cilinder verdwijnt int r cos(t) r dt = 2 r² aan de binnenkant.
        m.inhoud=m.inhoud+(pi()-4)*r*r*r/3;
        m.opp=m.opp+(pi()-4)*r*r;
    }
    const P w=kruis(u[0],u[1]);
    std::array<P,4> normaal{u[1],w,-u[1],-w};
    Lus a;
    for (auto& v : normaal) a.push_back(boog(p[0]+v*r,p[0]));
    m.vlak(keer(a));
    for (Index i=0;i<n;++i) {
        Lus b;
        auto& c=p[i+1];
        for (int j=0;j<4;++j) {
            auto& v=normaal[j];
            if (i+1==n) {
                b.push_back(boog(c+v*r,c));
                continue;
            }
            R h=dot(v,u[i+1]);
            eis(h==0 || abs(h)==1,"hoofdassen van verstekellipsen versprongen");
            P punt=c+(v-u[i]*h)*r;
            if (rond && j==2) punt=c+v*r;
            b.push_back(rond && (j==1 || j==2) ? boog(punt,c) : ellips(punt,c));
            // Dezelfde ellipspunt geprojecteerd op het nieuwe dwarsvlak.
            v=v-(u[i]+u[i+1])*h;
        }
        for (int j=0;j<4;++j) {
            int k=(j+1)%4;
            Rand terug=b[j];
            terug.p=b[k].p;
            m.cilinder({a[j],a[k].p,terug,b[j].p},p[i],u[i],r);
        }
        if (rond && i==0) {
            P buiten=c+normaal[2]*r;
            m.bol({boog(b[1].p,c),b[2],boog(buiten,c)},c,r);
            m.bol({boog(b[3].p,c),boog(buiten,c),b[2]},c,r);
            b[2].p=buiten;
        }
        a=std::move(b);
    }
    m.vlak(a);
}
}

void veelhoekpad(const Recept& o, Model& m) {
    eis(o.pad.size()>=3 && !o.profiel.empty(),"onvolledig veelhoekpad of ontbrekend profiel");
    Rij u;
    std::vector<R> lengte;
    for (Index i=1;i<o.pad.size();++i) {
        P v=o.pad[i]-o.pad[i-1];
        R l=norm(v);
        eis(l>0,"nultak op veelhoekpad");
        u.push_back(v/l);
        lengte.push_back(l);
    }
    if (o.profiel.front().straal==0) balk(o,u,lengte,m);
    else buis(o,u,lengte,m);
}
}
