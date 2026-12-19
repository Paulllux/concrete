// Frezen langs een pad: groeven, freesprogramma's en contactlijnen van het gereedschap.
#include "veeglichaam.h"
#include <algorithm>
#include "wis.h"

namespace wkern::lichaam {
namespace {
constexpr V3 Z{0,0,1};

struct Raam {
    V3 p,x;
    double k;
    V3 y() const {return kruis(Z,x);}
    V3 op(V3 q) const {return p+q[0]*x+q[1]*y()+q[2]*Z;}
};
using Baan=std::function<Raam(double)>;
struct Segment {
    Baan stand;
    std::string type;
    V3 centrum{};
};

Raam raam(V3 p,V3 v,V3 a) {
    double l=norm(v);
    if(!(l>1e-10) || std::abs(v[2])>1e-12*l) weiger("pad met stilstand of niet-horizontale raaklijn");
    return {p,eenheid(v),kruis(v,a)[2]/(l*l*l)};
}

Baan bezier(const Json& j) {
    if(j.size()!=4) weiger("alleen kubische Bezierbogen");
    V3 p=j[0].v3(),q=j[1].v3(),r=j[2].v3(),s=j[3].v3();
    return [=](double t) {
        double u=1-t;
        return raam(u*u*u*p+3*t*u*u*q+3*t*t*u*r+t*t*t*s,
                    3*u*u*(q-p)+6*t*u*(r-q)+3*t*t*(s-r),
                    6*u*(p-2*q+r)+6*t*(q-2*r+s));
    };
}

Segment boog(V3 p,V3 c,V3 as,double a,double b,V3 d={}) {
    if(norm(eenheid(as)-Z)>1e-12 || a==b) weiger("vlak pad vraagt verticale draaias en een hoek");
    c[2]=p[2];
    V3 x=p-c,y=kruis(Z,x);
    return {[=](double t) {
        double h=a+t*(b-a);
        V3 e=wis::cos(h)*x+wis::sin(h)*y;
        return raam(c+e+t*d,d+(b-a)*kruis(Z,e),-((b-a)*(b-a))*e);
    },norm(d)>0?"vrij":"boog",c};
}

std::vector<Segment> pad(const Json& j,V3 p) {
    if(is_soort(j,"bezier_raaklijn")) return {{bezier(j[1]),"vrij"}};
    if(is_soort(j,"gelijktijdig") && is_soort(j[1],"draai") && is_soort(j[2],"schuif"))
        return {boog(p,j[1][1][0].v3(),j[1][1][1].v3(),0,j[1][2].num()*PI/180,j[2][1].v3())};
    if(is_soort(j,"draai")) {
        auto b=lees_beweging(j);
        return {boog(p,b.p,b.as,b.van,b.tot)};
    }
    if(!is_soort(j,"pad") || j.size()<3) weiger("onbekende padbeweging");
    p=j[1].v3();
    std::vector<Segment> uit;
    for(size_t i=2;i<j.size();++i) {
        auto& m=j[i];
        if(is_soort(m,"schuif")) {
            auto d=m[1].v3();
            uit.push_back({[=](double t){return raam(p+t*d,d,{});},"lijn"});
        } else if(is_soort(m,"draai"))
            uit.push_back(boog(p,m[1][0].v3(),m[1][1].v3(),0,m[2].num()*PI/180));
        else weiger("onbekend segment van een pad");
        p=uit.back().stand(1).p;
    }
    return uit;
}

void blok(Schil& s,Doos b,Lus opening) {
    auto h=b.hoeken();
    for(int k=0;k<3;++k) for(int z=0;z<2;++z) {
        int a=z<<k,i=1<<((k+1)%3),j=1<<((k+2)%3);
        if(!z) std::swap(i,j);
        auto l=poly({h[a],h[a|i],h[a|i|j],h[a|j]});
        if(k==2 && z) s.vlak(l,{om(opening)});
        else s.vlak(l);
    }
}

// Op elk horizontaal niveau is de snede van het gereedschap een schijf.
// De contactlijnen zijn de parallellen links en rechts van de baan.
// Bij een rechte of cirkelboog zijn ook hun omhullenden elementair.
struct Zijde {
    std::function<V3(double,double)> grens; // parameter langs de rand, straal
    std::string type;
    V3 c{},as{};
    double R=0;
    Drager drager(double kern,double r,bool recht) const {
        if(type=="vrij") return {};
        if(type=="lijn") return recht?plat():cilinder(grens(0,kern),as,r);
        double groot=norm(grens(0,kern)-c);
        if(recht) return cilinder(c,Z,groot);
        if(groot<1e-11) return bol(c,r);
        return torus(c,Z,groot,r);
    }
};
std::vector<Zijde> contour(const std::vector<Segment>& pad,bool gesloten=false) {
    std::vector<Zijde> uit;
    for(int kant:{1,-1}) {
        for(size_t i=0;i<pad.size();++i) {
            Segment b=pad[kant>0?i:pad.size()-1-i];
            uit.push_back({[=](double t,double r) {
                Raam f=b.stand(kant>0?t:1-t);
                return f.p-kant*r*f.y();
            },b.type,b.centrum,b.stand(0).x});
        }
        if(gesloten) continue;
        Raam f=kant>0?pad.back().stand(1):pad.front().stand(0);
        uit.push_back({[=](double t,double r){return f.p+kant*r*(wis::sin(PI*t)*f.x-wis::cos(PI*t)*f.y());},
                       "kap",f.p});
    }
    return uit;
}

// Een gesloten pad sluit aan met dezelfde raaklijn, en twee stukken die langs het pad verder dan een
// halve freesomtrek uiteen liggen blijven meer dan twee freesstralen van elkaar: de band om het pad
// overlapt zichzelf niet, ook niet op afstand (gemeten op de proefpunten).
void sluiting(const std::vector<Raam>& proef,double R) {
    const V3 a=proef.front().p,b=proef.back().p;
    if(norm(b-a)>1e-9*(1+norm(a)) || norm(proef.front().x-proef.back().x)>1e-10)
        weiger("gesloten pad sluit niet aan met dezelfde raaklijn");
    std::vector<double> s{0};
    for(size_t i=1;i<proef.size();++i) s.push_back(s.back()+norm(proef[i].p-proef[i-1].p));
    const double L=s.back();
    for(size_t i=0;i<proef.size();++i) for(size_t j=i+1;j<proef.size();++j) {
        double d=s[j]-s[i];
        if(std::min(d,L-d)>=PI*R && norm(proef[i].p-proef[j].p)<=2*R*(1+1e-3))
            weiger("gesloten pad komt binnen twee freesstralen van zichzelf");
    }
}

void spoor(Schil& s,const std::vector<Segment>& pad,double R,double r,double z,bool vrij,const Doos& b,
           bool gesloten=false) {
    const double kern=R-r;
    if(!(R>=r && r>0 && z<=0) || (!vrij && z-r<=b.lo[2])) weiger("pad doorsnijdt de bodem of ligt boven het blok");
    std::vector<Raam> proef;
    for(auto& segment:pad) {
        if(!proef.empty() && norm(proef.back().x-segment.stand(0).x)>1e-10)
            weiger("niet-rakende overgang in pad");
        for(int i=0;i<=128;++i) {
            auto f=segment.stand(i/128.);
            if(!(R*std::abs(f.k)<1)) weiger("zelfsnijding op een omgeslagen parallelkromme van het pad");
            if(!gesloten) for(auto& g:proef) if(dot(f.x,g.x)<-1e-12)
                weiger("overlap tussen ver uiteenliggende stukken van het pad niet uitgesloten");
            proef.push_back(f);
            if(!vrij) {
                if(std::abs(f.p[2]-b.hi[2])>1e-12) weiger("pad ligt niet op het bovenvlak");
                for(int k:{0,1}) if(f.p[k]-R<=b.lo[k] || f.p[k]+R>=b.hi[k])
                    weiger("pad te dicht bij de rand van het blok");
            }
        }
    }
    if(gesloten) sluiting(proef,R);
    Lus opening,bodem;
    // Bij een gesloten pad: de randen rechts (kant 1, vooruit) en links (kant -1, achteruit) apart.
    std::array<Lus,2> rand,vloer;
    auto zijden=contour(pad,gesloten);
    for(size_t i=0;i<zijden.size();++i) {
        auto a=zijden[i];
        const int k=i<pad.size()?0:1;
        auto rond=[=](double u,double v) {
            double h=(v-1)*PI/2;
            return a.grens(u,kern+r*wis::cos(h))+(z+r*wis::sin(h))*Z;
        };
        auto d=a.drager(kern,r,false);
        d.c=d.c+z*Z;
        s.stuk(rond,d,!vrij);
        if(vrij) {
            s.stuk([=](double u,double v){return a.grens(u,r*wis::cos(PI*v/2))+r*wis::sin(PI*v/2)*Z;},d);
        } else {
            if(kern>0) (gesloten?vloer[k]:bodem).push_back([=](double u){return rond(u,0);});
            if(z<0) s.stuk([=](double u,double v){return a.grens(u,R)+(1-v)*z*Z;},a.drager(R,r,true),true);
            (gesloten?rand[k]:opening).push_back([=](double t){return a.grens(t,R);});
        }
    }
    if(!vrij && gesloten) {
        // De buitenste rand loopt tegen de klok in (gezien van boven). Het werkstuk krijgt een gat,
        // het eiland binnen de groef een eigen bovenvlak, de bodem is een ring.
        double opp=0;
        for(auto& f:rand[0]) for(int i=0;i<64;++i) {
            V3 p=f(i/64.),q=f((i+1)/64.);
            opp+=p[0]*q[1]-q[0]*p[1];
        }
        const int buiten=opp>0?0:1;
        if(kern>0) s.vlak(vloer[buiten],{vloer[1-buiten]});
        s.vlak(om(rand[1-buiten]));
        blok(s,b,rand[buiten]);
        return;
    }
    if(!vrij) {
        if(!bodem.empty()) s.vlak(bodem);
        blok(s,b,opening);
    }
}

// Een frees met de as voorover in het raakvlak. In het rijdende
// stelsel is de snelheid per booglengte (1-k*y,k*x,0). Op de mantel
// bepaalt n.v=0 de azimut, op de ronding de hoek van de profielboog.
void voorover(Schil& s,Baan pad,const Doos& b,V3 p,V3 q,double R,double r) {
    auto as=eenheid(q-p);
    double c=as[2],d=as[0],voet=R-r,z=p[2];
    if(!(c>0 && d>0 && std::abs(as[1])<1e-12 && voet>0 && r>0 && norm(q-p)>r &&
         z+d*voet<0 && z+c*r+d*R>0 && q[2]>d*R && b.lo[2]<z-d*voet-r*(1-c)))
        weiger("hellende frees: eindvlak of snede van de ronding ligt buiten het bereik");
    auto rad=[=](double a){return V3{c*wis::cos(a),wis::sin(a),-d*wis::cos(a)};};
    auto mantel=[=](double a,double v){return p+v*as+R*rad(a);};
    auto rond=[=](double a,double h){return p+(r*(1-wis::sin(h)))*as+(voet+r*wis::cos(h))*rad(a);};
    auto raak=[=](double k,double a){
        return wis::atan2(c*wis::cos(a)+k*d*r*wis::sin(a),d*(1-k*voet*wis::sin(a)));
    };
    double grens=wis::acos((z+c*r)/(d*R));
    auto afsnede=[=](double a) {
        double x=d*wis::cos(a);
        return wis::asin((z+c*r-voet*x)/(r*wis::hypot(c,x)))-wis::atan(x/c);
    };
    auto top=[=](double a){return (d*R*wis::cos(a)-z)/c;};
    auto hoek=[=](double k,double u,int kant) {
        double l=0,h=grens;
        for(int i=0;i<52;++i) {
            double m=(l+h)/2;
            if(m<PI/2+kant*wis::atan(k*d*(r+u*(top(m)-r))/c)) l=m; else h=m;
        }
        return kant*(l+h)/2;
    };
    auto interval=[=](double k,int kant,double v) {
        return V2{kant<0?-grens:hoek(k,v,kant?1:-1),kant>0?grens:hoek(k,v,kant?-1:1)};
    };
    auto rol=[=](double t,double u) {
        auto f=pad(t);
        auto h=interval(f.k,0,0);
        double a=h[0]+u*(h[1]-h[0]);
        return f.op(rond(a,raak(f.k,a)));
    };
    // De drie contactbogen moeten volledig onder het bovenvlak
    // beginnen. Sluit een dubbele passage van de frees uit door
    // de lokale kromming te beperken en een monotone baan te eisen.
    double X=(R+d*std::max(d*voet+r*(1-c),-z))/c;
    for(int i=0;i<=128;++i) {
        auto f=pad(i/128.);
        double k=std::abs(f.k);
        if(f.x[0]<-1e-12 || f.x[1]<-1e-12 || k*std::sqrt(2.)*X>=1 ||
           k*d*d*R>=c*c || z+c*r+k*d*d*R*r/c>=0 || f.p[2]!=b.hi[2])
            weiger("hellende frees: mogelijke meervoudige passage of contact boven de snede");
        for(int j:{0,1}) if(f.p[j]-X<=b.lo[j] || f.p[j]+X>=b.hi[j])
            weiger("hellende frees: zijrand van de plaat in bereik");
    }
    s.stuk(rol);
    Lus gat(6),bodem;
    for(int kant:{-1,1}) {
        auto wand=[=](double t,double u) {
            auto f=pad(t);
            double a=hoek(f.k,u,kant);
            return f.op(mantel(a,r+u*(top(a)-r)));
        };
        s.stuk(wand,{},kant<0);
        gat[kant<0?0:2]=[=](double t){return wand(kant<0?t:1-t,1);};
    }
    for(bool begin:{true,false}) {
        auto f=pad(begin?0:1);
        V3 n=d*f.x+c*Z;
        auto tor=torus(f.op(p+r*as),n,voet,r);
        for(int kant:{-1,0,1}) {
            if(!begin && kant) continue;
            auto boogvlak=[=](double u,double v) {
                auto h=interval(f.k,kant,0);
                double a=h[0]+u*(h[1]-h[0]),x=kant?0:raak(f.k,a);
                return f.op(rond(a,begin?x+v*(PI/2-x):v*x));
            };
            s.stuk(boogvlak,tor);
            if(begin) bodem.push_back([=](double u){return boogvlak(u,1);});
            if(begin==(kant!=0)) {
                auto zij=[=](double u,double v) {
                    auto h=interval(f.k,kant,v);
                    double a=h[0]+u*(h[1]-h[0]);
                    return f.op(mantel(a,r+v*(top(a)-r)));
                };
                s.stuk(zij,cilinder(f.op(p),n,R),true);
                gat[kant==0?1:kant>0?3:5]=[=](double u){return zij(u,1);};
            }
        }
        if(begin) {
            auto rug=[=](double u,double v) {
                double a=grens+u*(2*PI-2*grens),x=afsnede(a);
                return f.op(rond(a,x+v*(PI/2-x)));
            };
            s.stuk(rug,tor);
            bodem.push_back([=](double u){return rug(u,1);});
            gat[4]=[=](double u){return rug(u,0);};
            s.vlak(bodem);
        }
    }
    blok(s,b,gat);
}
}

// Een freesprogramma als pad: ronden op vaste hoogte langs hetzelfde pad, verbonden door verticale
// duiken in een punt van dat pad. Een rechtopstaande cilinder met voetronding wordt naar boven niet
// smaller. Dus ligt wat een hogere ronde of een duik tot hoogstens de diepste ronde wegneemt binnen het
// spoor van die diepste ronde, zolang de frees daar tot boven het werkstuk reikt: het programma neemt
// precies weg wat de diepste ronde wegneemt. Zonder duiken: alleen een gesloten ronde (anders onveranderd).
static bool freesprogramma(const Json& j,double top,double lengte,std::vector<Segment>& ronde,double& hoogte,
                           bool& gesloten) {
    if(!is_soort(j,"pad") || j.size()<3) return false;
    auto verticaal=[](const Json& m){
        if(!is_soort(m,"schuif")) return false;
        V3 d=m[1].v3();
        return d[0]==0 && d[1]==0 && d[2]!=0;
    };
    auto vlak=[](const Json& m){return is_soort(m,"draai") || (is_soort(m,"schuif") && m[1].v3()[2]==0);};
    bool duik=false;
    for(size_t i=2;i<j.size();++i) {
        duik=duik || verticaal(j[i]);
        if(!verticaal(j[i]) && !vlak(j[i])) {
            if(duik) weiger(is_soort(j[i],"schuif")?
                "freesprogramma met schuine schuifbewegingen: de vereniging van elkaar overlappende schuine banen "
                "(snijkrommen tussen hun schuine cilinders en bollen) ontbreekt":
                "freesprogramma: alleen vlakke ronden en verticale duiken");
            return false;
        }
    }
    struct Ronde {V3 begin,eind; std::vector<size_t> stukken; std::vector<Segment> pad;};
    std::vector<Ronde> ronden;
    std::vector<std::pair<V3,V3>> duiken;
    V3 p=j[1].v3();
    bool nieuw=true;
    for(size_t i=2;i<j.size();++i) {
        auto& m=j[i];
        if(verticaal(m)) {
            duiken.push_back({p,p+m[1].v3()});
            p=p+m[1].v3();
            nieuw=true;
            continue;
        }
        if(nieuw) ronden.push_back({p,p,{},{}});
        nieuw=false;
        auto& r=ronden.back();
        if(is_soort(m,"schuif")) {
            V3 d=m[1].v3(),a=p;
            r.pad.push_back({[=](double t){return raam(a+t*d,d,{});},"lijn"});
        } else r.pad.push_back(boog(p,m[1][0].v3(),m[1][1].v3(),0,m[2].num()*PI/180));
        r.stukken.push_back(i);
        p=r.pad.back().stand(1).p;
        r.eind=p;
    }
    if(ronden.empty()) weiger("freesprogramma zonder ronde");
    const auto& eerste=ronden.front();
    const double tol=1e-9*(1+norm(eerste.begin));
    auto vlakaf=[&](V3 a,V3 b){return wis::hypot(a[0]-b[0],a[1]-b[1]);};
    gesloten=vlakaf(eerste.eind,eerste.begin)<=tol;
    if(!duik && !gesloten) return false;
    size_t diepste=0;
    for(size_t k=0;k<ronden.size();++k) {
        auto& r=ronden[k];
        bool gelijk=r.stukken.size()==eerste.stukken.size() && vlakaf(r.begin,eerste.begin)<=tol;
        for(size_t i=0;gelijk && i<r.stukken.size();++i) {
            auto& x=j[r.stukken[i]];
            auto& y=j[eerste.stukken[i]];
            if(is_soort(x,"schuif")) gelijk=is_soort(y,"schuif") && x[1].v3()==y[1].v3();
            else gelijk=is_soort(y,"draai") && x[2].num()==y[2].num() &&
                        vlakaf(x[1][0].v3(),y[1][0].v3())==0 && x[1][1].v3()==y[1][1].v3();
        }
        if(!gelijk) weiger("freesprogramma: ronden langs verschillende paden");
        if(r.begin[2]<ronden[diepste].begin[2]) diepste=k;
    }
    hoogte=ronden[diepste].begin[2];
    for(auto& d:duiken) {
        bool op_pad=false;
        for(auto& r:ronden) op_pad=op_pad || vlakaf(d.first,r.begin)<=tol || vlakaf(d.first,r.eind)<=tol;
        if(!op_pad || std::min(d.first[2],d.second[2])<hoogte-tol)
            weiger("freesprogramma: duik buiten het pad of dieper dan de diepste ronde");
    }
    if(!(hoogte+lengte>top)) weiger("freesprogramma: frees reikt in de diepste ronde niet boven het werkstuk");
    ronde.clear();
    for(auto& g:ronden[diepste].pad) {
        auto f=g.stand;
        V3 c=g.centrum;
        c[2]=top;
        ronde.push_back({[=](double t){Raam q=f(t); q.p[2]=top; return q;},g.type,c});
    }
    return true;
}

void wielpad(Schil&,const Json&);

void langs_pad(Schil& s,const Json& o) {
    auto& j=*o.veld("gereedschap");
    auto& m=*o.veld("beweging");
    auto werk=o.veld("werkstuk");
    Doos b;
    if(werk) {
        if(!is_soort(*werk,"doos") || werk->size()!=3) weiger("vlak pad vraagt horizontale doos");
        b=lees_doos(*werk);
    }
    if(is_soort(j,"bol")) {
        double r=j[2].num();
        auto baan=pad(m,j[1].v3());
        if(is_soort(m,"bezier_raaklijn") && norm(j[1].v3())>0) weiger("bol buiten oorsprong van padraam");
        spoor(s,baan,r,r,0,!werk,b);
    } else if(werk && is_soort(j,"cilinder_met_voetronding")) {
        auto p=j[1].v3(),q=j[2].v3();
        if(p[0]!=0 || p[1]!=0 || q[2]<=0) weiger("afgeronde cilinder moet boven het pad uitsteken");
        if(norm(eenheid(q-p)-Z)>1e-12) {
            if(!is_soort(m,"bezier_raaklijn")) weiger("hellende frees vraagt een raaklijnraam");
            return voorover(s,bezier(m[1]),b,p,q,j[3].num(),j[4].num());
        }
        if(is_soort(m,"bezier_raaklijn")) {
            auto f=bezier(m[1]);
            for(int i=0;i<64;++i) {
                if(j[3].num()*std::abs(f(i/64.).k)>=1) {
                    return luspad(s,o);
                }
            }
        }
        // Alleen schuifbewegingen, waarvan ten minste een schuin: vereniging van de banen.
        if(is_soort(m,"pad") && m.size()>2) {
            bool schuif=true,schuin=false;
            for(size_t i=2;i<m.size();++i) {
                if(!is_soort(m[i],"schuif")) {schuif=false;break;}
                V3 d=m[i][1].v3();
                if(d[2]!=0 && (d[0]!=0 || d[1]!=0)) schuin=true;
            }
            if(schuif && schuin) return banen(s,o);
        }
        std::vector<Segment> ronde;
        double hoogte=0;
        bool gesloten=false;
        if(freesprogramma(m,b.hi[2],q[2],ronde,hoogte,gesloten))
            return spoor(s,ronde,j[3].num(),j[4].num(),hoogte-b.hi[2]+p[2]+j[4].num(),false,b,gesloten);
        spoor(s,pad(m,{}),j[3].num(),j[4].num(),p[2]+j[4].num(),false,b);
    } else if(is_soort(j,"torus")) wielpad(s,o);
    else weiger("pad vereist een kogel of een rechtopstaande afgeronde cilinder");
}
}
