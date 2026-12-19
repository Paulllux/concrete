// STEP van geveegde schillen: B-splinepassing van vrije dragers en hun randen.
// In Bestand, zodat ook deze grenzen dezelfde AP214-entiteiten delen.
    double pasfout=0;
    Tekst veegwand(const lichaam::Vlak& vlak,double schaal,std::vector<Benadering>& pool,int lijnen=8) {
        const auto& f=vlak.eigen?vlak.eigen:vlak.f;
        // Een tensoraanpassing in twee richtingen. De knopen zijn de vereniging
        // van de adaptieve verdelingen langs voldoende veel isoparameterlijnen.
        // Toets daarna elke cel in twee dimensies buiten de interpolatieknopen.
        using B=Benadering;
        static const B::Matrix m;
        const double tol=std::min(5e-9,1e-9*schaal);
        auto verdeling=[&](bool v) {
            std::vector<double> k;
            for(int j=0;j<=lijnen;++j) {
                double a=double(j)/lijnen;
                auto lijn=[&](double t){return v?f(a,t):f(t,a);};
                B b(lijn,lijn(0),lijn(1),tol/4);
                k.insert(k.end(),b.knopen.begin(),b.knopen.end());
            }
            std::stable_sort(k.begin(),k.end());
            k.erase(std::unique(k.begin(),k.end()),k.end());
            return k;
        };
        auto u=verdeling(false),v=verdeling(true);
        if(u.size()*v.size()>4096) weiger("teveel knopen in de omhullende");
        const int n=B::graad;
        double grootste=0;
        std::vector<std::vector<V>> net(n*(u.size()-1)+1,std::vector<V>(n*(v.size()-1)+1));
        for(size_t a=0;a+1<u.size();++a) for(size_t b=0;b+1<v.size();++b) {
            auto waarde=[&](double x,double y){return f(u[a]+x*(u[a+1]-u[a]),v[b]+y*(v[b+1]-v[b]));};
            B::Stuk p[n+1],q;
            for(int i=0;i<=n;++i) {
                for(int j=0;j<=n;++j) q[j]=waarde(m.t[i],m.t[j]);
                p[i]=B::pas(q);
            }
            for(int j=0;j<=n;++j) {
                for(int i=0;i<=n;++i) q[i]=p[i][j];
                q=B::pas(q);
                for(int i=0;i<=n;++i) net[n*a+i][n*b+j]=p[i][j]=q[i];
            }
            for(int j=0;j<2*n;++j) {
                double y=(j+.5)/(2*n);
                for(int i=0;i<=n;++i) q[i]=B::waarde(p[i],y);
                for(int i=0;i<2*n;++i) {
                    double x=(i+.5)/(2*n);
                    double d=norm(B::waarde(q,x)-waarde(x,y));
                    if(!(d<=tol)) {
                        // De grootste kromming kan tussen twee meetlijnen liggen.
                        if(lijnen<128) return veegwand(vlak,schaal,pool,2*lijnen);
                        weiger("tussentoets van de B-spline buiten tolerantie");
                    }
                    grootste=std::max(grootste,d);
                }
            }
        }
        pasfout=std::max(pasfout,grootste);
        // Een regelvlak (lineair in een parameter) exact lineair in die richting: de ruis van
        // de passing (1e-13) laat anders de normaal van teken wisselen waar het vlak naar een
        // pool of een vouw toe smal wordt, en dan is het vlak daar niet meer eenduidig.
        if(vlak.regeltoets) {
            const size_t nu=net.size(),nv=net[0].size();
            auto plaats=[&](const std::vector<double>& k,size_t r){size_t a=std::min(r/n,k.size()-2);return k[a]+double(r-n*a)/n*(k[a+1]-k[a]);};
            const double ruis=1e-11*std::max(1.,schaal);
            for(int richting=0;richting<2;++richting) {
                const size_t ni=richting?nv:nu,nj=richting?nu:nv;
                auto& kn=richting?v:u;
                auto P=[&](size_t i,size_t j)->V& {return richting?net[j][i]:net[i][j];};
                double afw=0;
                for(size_t i=1;i+1<ni;++i) for(size_t j=0;j<nj;++j) {
                    const double g=plaats(kn,i);
                    afw=std::max(afw,norm(P(i,j)-(P(0,j)+(P(ni-1,j)-P(0,j))*g)));
                }
                if(!(afw<ruis)) continue;
                for(size_t i=1;i+1<ni;++i) for(size_t j=0;j<nj;++j) P(i,j)=P(0,j)+(P(ni-1,j)-P(0,j))*plaats(kn,i);
                break;
            }
        }
        // Bij een pool zijn twee randkrommen in de ruimte rakend.
        // Neem daar dezelfde controlerij als in het vlak zodat de
        // projectie van de ribbe tot aan het eindpunt eenduidig blijft.
        for(int j=0;j<4;++j) {
            int k=vlak.zijden[j];
            if(!k || (vlak.zijden[(j+1)%4] && vlak.zijden[(j+3)%4])) continue;
            auto& rand=pool[std::abs(k)-1];
            if(!rand.polen.empty()) continue;
            rand.knopen=(j%2?v:u);
            if(j%2) rand.polen=j==1?net.back():net.front();
            else for(auto& rij:net) rand.polen.push_back(j==0?rij.front():rij.back());
            if((j<2)!=(k>0)) {
                std::reverse(rand.polen.begin(),rand.polen.end());
                std::reverse(rand.knopen.begin(),rand.knopen.end());
                for(auto& t:rand.knopen) t=1-t;
            }
        }
        Lijst rijen,ku,kv,mu,mv;
        auto vul=[&](const std::vector<double>& k,Lijst& kn,Lijst& mult) {
            for(double t:k) {
                kn.push_back(getal(t));
                mult.push_back(std::to_string(n+(t==0 || t==1)));
            }
        };
        vul(u,ku,mu);vul(v,kv,mv);
        for(auto& rij:net) {
            Lijst r;
            for(V p:rij) r.push_back(punt(p));
            rijen.push_back(lijst(r));
        }
        return zet("B_SPLINE_SURFACE_WITH_KNOTS('',"+std::to_string(n)+","+std::to_string(n)+","+
            lijst(rijen)+",.UNSPECIFIED.,.F.,.F.,.F.,"+lijst(mu)+","+lijst(mv)+","+lijst(ku)+","+lijst(kv)+",.UNSPECIFIED.)");
    }

    Tekst veegrand(const lichaam::Kromme& f,V p,V q,const Benadering& pool) {
        V u=f(.5)-p,v=q-p,w=kruis(u,v);
        const double l=norm(v),tol=std::max(1e-11,1e-11*l);
        auto past=[&](auto afstand) {
            for(int j=1;j<48;++j) if(!(afstand(f(j/48.))<tol)) return false;
            return true;
        };
        if(past([&](V x){return norm(kruis(x-p,v))/l;})) return kromme(Boog{Boog::lijn},p,q);
        if(norm(w)>tol*l) {
            V c=p+(kruis(v,w)*in(u,u)+kruis(w,u)*in(v,v))*(.5/in(w,w));
            double r=norm(p-c);
            V z=een(w);
            if(past([&](V x){return wis::hypot(in(z,x-c),norm(x-c)-r);}))
                return cirkel(c,z,een(p-c),r);
        }
        if(!pool.polen.empty()) return spline(pool,3);
        // Waar twee lappen bijna samenvallen (naar een ontaard eind) is de snijkromme
        // dwars op zichzelf maar tot op ruis bepaald, terwijl elk punt op beide lappen
        // ligt. Past de strenge grens niet, dan een ruimere: de ribbe blijft binnen de
        // gemeten grens van de punten, die op beide vlakken liggen.
        for(double tol:{2e-9,2e-8,2e-7}) {
            try { return spline(Benadering(f,p,q,tol),3); }
            catch(const NietOndersteund& e) { if(tol>1e-7 || std::string(e.what()).find("te steil")==std::string::npos) throw; }
        }
        weiger("snijtak te steil voor B-spline");
    }

    Lijst vorm(const lichaam::Schil& g) {
        Lijst knopen,randen,lichamen,holten;
        std::map<int,Lijst> delen;
        V lo=g.punten.front(),hi=lo;
        for(auto p:g.punten) {
            knopen.push_back(knoop(p));
            for(int i=0;i<3;++i) {lo[i]=std::min(lo[i],p[i]);hi[i]=std::max(hi[i],p[i]);}
        }
        double schaal=norm(hi-lo);
        std::vector<Benadering> pool(g.ribben.size());
        std::vector<Tekst> vrij;
        for(auto& v:g.vlakken) if(v.d.type=="spline") vrij.push_back(veegwand(v,schaal,pool));
        auto volgende=vrij.begin();
        for(auto& e:g.ribben) {
            auto k=veegrand(e.f,g.punten[e.a],g.punten[e.b],pool[randen.size()]);
            randen.push_back(ribbe(knopen[e.a],knopen[e.b],k));
        }
        for(auto& vlak:g.vlakken) {
            Lijst lussen;
            for(auto& l:vlak.lussen) {
                Lijst r;
                for(int k:l) r.push_back(gericht(randen[std::abs(k)-1],k>0));
                lussen.push_back(lus(r,lussen.empty()));
            }
            auto& d=vlak.d;
            Tekst ref;
            if(d.type=="spline") ref=*volgende++;
            else {
                Oppervlak a{S::vlak,d.c,d.as};
                a.r=d.r;
                if(d.type=="cylinder") a.soort=S::cilinder;
                if(d.type=="sphere") {
                    a.soort=S::bol;
                    if(vlak.f) {
                        auto p=vlak.f(.5,.5)-a.p;
                        a.z=een(kruis(p,vlak.f(.51,.5)-vlak.f(.49,.5)));
                    }
                }
                if(d.type=="torus") {a.soort=S::torus;a.k=d.r;a.r=d.s;}
                if(d.type=="cone") {
                    a.soort=S::kegel;
                    a.k=wis::tan(std::abs(d.s));
                    if(d.s<0) a.z=a.z*(-1);
                }
                a.x=dwars(a.z);
                auto toets=[&](V p) {
                    double e=a.fout(p);
                    if(!(e<=1e-8*schaal)) weiger("punt buiten analytische drager "+d.type);
                    pasfout=std::max(pasfout,e);
                };
                for(auto& l:vlak.lussen) for(int id:l)
                    for(int i=0;i<=24;++i) toets(g.ribben[std::abs(id)-1].f(i/24.));
                if(vlak.f) for(int i=0;i<18;++i) for(int j=0;j<18;++j) toets(vlak.f((i+.5)/18,(j+.5)/18));
                ref=drager(a);
            }
            delen[vlak.deel].push_back(zet("ADVANCED_FACE('',"+lijst(lussen)+","+ref+","+ja(vlak.positief)+")"));
        }
        for(auto& [deel,vlakken]:delen) {
            auto s=zet("CLOSED_SHELL('',"+lijst(vlakken)+")");
            if(deel<0) holten.push_back(zet("ORIENTED_CLOSED_SHELL('',*,"+s+",.T.)"));
            else if(deel==0 && !holten.empty()) lichamen.push_back(zet("BREP_WITH_VOIDS('',"+s+","+lijst(holten)+")"));
            else lichamen.push_back(zet("MANIFOLD_SOLID_BREP('',"+s+")"));
        }
        return lichamen;
    }
