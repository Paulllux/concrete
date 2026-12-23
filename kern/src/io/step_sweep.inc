// STEP of swept shells: B-spline fits of free surfaces and their edges. Inside File, so that these bounds share
// the same AP214 entities too.
    double fit_error=0;
    // The control points mesh[i][j] of a free wall over the knots u and v, the largest error measured, and the points as text, row by row.
    struct Wall { std::vector<double> u,v; std::vector<std::vector<V>> mesh; double error=0; List text; };
    static Wall fit_wall(const body_sweep::Face& face,double scale,int lines=8) {
        const auto& f=face.own?face.own:face.f;
        // f along a line of constant second parameter.
        auto along=[&](double y)->body_sweep::Curve {
            if(face.own || !face.line) return [&f,y](double x) {return f(x,y);};
            return [l=face.line(y,false)](double x) {V p;l(x,p,nullptr,nullptr);return p;};
        };
        // A tensor fit in two directions. The knots are the union of the adaptive subdivisions along enough
        // isoparametric lines. Then test every cell in two dimensions off the interpolation nodes.
        using B=Approximation;
        static const B::Matrix m;
        const double tol=std::min(5e-9,1e-9*scale);
        auto distribution=[&](bool v) {
            std::vector<double> k;
            for(int j=0;j<=lines;++j) {
                double a=double(j)/lines;
                const body_sweep::Curve line=v?[&f,a](double t){return f(a,t);}:along(a);
                B b(line,line(0),line(1),tol/4,face.own?face.own_kinks[v]:std::vector<double>{});
                k.insert(k.end(),b.knots.begin(),b.knots.end());
            }
            std::stable_sort(k.begin(),k.end());
            k.erase(std::unique(k.begin(),k.end()),k.end());
            return k;
        };
        auto u=distribution(false),v=distribution(true);
        if(u.size()*v.size()>4096) refuse("too many knots in the envelope");
        const int n=B::degree;
        double largest=0;
        std::vector<std::vector<V>> mesh(n*(u.size()-1)+1,std::vector<V>(n*(v.size()-1)+1));
        for(size_t a=0;a+1<u.size();++a) for(size_t b=0;b+1<v.size();++b) {
            auto row=[&](double y) {
                return [&,l=along(v[b]+y*(v[b+1]-v[b]))](double x){return l(u[a]+x*(u[a+1]-u[a]));};
            };
            B::Piece p[n+1],q;
            for(int j=0;j<=n;++j) {
                const auto value=row(m.t[j]);
                for(int i=0;i<=n;++i) p[i][j]=value(m.t[i]);
            }
            for(int i=0;i<=n;++i) p[i]=B::fit(p[i]);
            for(int j=0;j<=n;++j) {
                for(int i=0;i<=n;++i) q[i]=p[i][j];
                q=B::fit(q);
                for(int i=0;i<=n;++i) mesh[n*a+i][n*b+j]=p[i][j]=q[i];
            }
            for(int j=0;j<2*n;++j) {
                double y=(j+.5)/(2*n);
                const auto value=row(y);
                for(int i=0;i<=n;++i) q[i]=B::value(p[i],y);
                for(int i=0;i<2*n;++i) {
                    double x=(i+.5)/(2*n);
                    double d=norm(B::value(q,x)-value(x));
                    if(!(d<=tol)) {
                        // The largest curvature can lie between two measurement lines.
                        if(lines<128) return fit_wall(face,scale,2*lines);
                        refuse("intermediate check of the B-spline out of tolerance");
                    }
                    largest=std::max(largest,d);
                }
            }
        }
        // A ruled surface (linear in one parameter) exactly linear in that direction: otherwise the noise of
        // the fit (1e-13) flips the sign of the normal where the face narrows toward a pole or a fold, and the
        // surface is no longer one-to-one there.
        if(face.rule_check) {
            const size_t t_now=mesh.size(),nv=mesh[0].size();
            auto place=[&](const std::vector<double>& k,size_t r){size_t a=std::min(r/n,k.size()-2);return k[a]+double(r-n*a)/n*(k[a+1]-k[a]);};
            const double noise=1e-11*std::max(1.,scale);
            for(int direction=0;direction<2;++direction) {
                const size_t ni=direction?nv:t_now,nj=direction?t_now:nv;
                auto& kn=direction?v:u;
                auto P=[&](size_t i,size_t j)->V& {return direction?mesh[j][i]:mesh[i][j];};
                double dev=0;
                for(size_t i=1;i+1<ni;++i) for(size_t j=0;j<nj;++j) {
                    const double g=place(kn,i);
                    dev=std::max(dev,norm(P(i,j)-(P(0,j)+(P(ni-1,j)-P(0,j))*g)));
                }
                if(!(dev<noise)) continue;
                for(size_t i=1;i+1<ni;++i) for(size_t j=0;j<nj;++j) P(i,j)=P(0,j)+(P(ni-1,j)-P(0,j))*place(kn,i);
                break;
            }
        }
        List text;
        for(auto& row:mesh) for(V p:row) text.push_back(vector_text("CARTESIAN_POINT",p));
        return {std::move(u),std::move(v),std::move(mesh),largest,std::move(text)};
    }
    Text sweep_wall(const body_sweep::Face& face,const Wall& wall,std::vector<Approximation>& pole) {
        const int n=Approximation::degree;
        auto& [u,v,mesh,error,text]=wall;
        fit_error=std::max(fit_error,error);
        // At a pole two edge curves in space are tangent. Take the same control row there as in the surface, so
        // that the projection of the edge stays unambiguous up to the end point.
        for(int j=0;j<4;++j) {
            int k=face.sides[j];
            if(!k || (face.sides[(j+1)%4] && face.sides[(j+3)%4])) continue;
            auto& edge=pole[std::abs(k)-1];
            if(!edge.poles.empty()) continue;
            edge.knots=(j%2?v:u);
            if(j%2) edge.poles=j==1?mesh.back():mesh.front();
            else for(auto& row:mesh) edge.poles.push_back(j==0?row.front():row.back());
            if((j<2)!=(k>0)) {
                std::reverse(edge.poles.begin(),edge.poles.end());
                std::reverse(edge.knots.begin(),edge.knots.end());
                for(auto& t:edge.knots) t=1-t;
            }
        }
        List rows,ku,kv,mu,mv;
        auto fill=[&](const std::vector<double>& k,List& kn,List& mult) {
            for(double t:k) {
                kn.push_back(number(t));
                mult.push_back(std::to_string(n+(t==0 || t==1)));
            }
        };
        fill(u,ku,mu);fill(v,kv,mv);
        for(auto next=text.begin();rows.size()<mesh.size();) {
            List r;
            while(r.size()<mesh[0].size()) r.push_back(part(*next++));
            rows.push_back(list(r));
        }
        return set("B_SPLINE_SURFACE_WITH_KNOTS('',"+std::to_string(n)+","+std::to_string(n)+","+
            list(rows)+",.UNSPECIFIED.,.F.,.F.,.F.,"+list(mu)+","+list(mv)+","+list(ku)+","+list(kv)+",.UNSPECIFIED.)");
    }

    // The curve of an edge: a line, a circle, or a fit when the arc is a spline, then with its control points as text.
    struct EdgeFit { Arc arc; Approximation fit; List text; };
    static EdgeFit fit_edge(const body_sweep::Curve& f,V p,V q,const Approximation& pole,const std::vector<double>& kinks) {
        V u=f(.5)-p,v=q-p,w=cross(u,v);
        const double l=norm(v),tol=std::max(1e-11,1e-11*l);
        auto past=[&](auto distance) {
            for(int j=1;j<48;++j) if(!(distance(f(j/48.))<tol)) return false;
            return true;
        };
        if(past([&](V x){return norm(cross(x-p,v))/l;})) return {Arc{Arc::line},{}};
        if(norm(w)>tol*l) {
            V c=p+(cross(v,w)*in(u,u)+cross(w,u)*in(v,v))*(.5/in(w,w));
            double r=norm(p-c);
            V z=one(w);
            if(past([&](V x){return dmath::hypot(in(z,x-c),norm(x-c)-r);}))
                return {Arc{Arc::circle,c,z,one(p-c),r},{}};
        }
        if(!pole.poles.empty()) return {Arc{Arc::spline},pole};
        // Where two patches nearly coincide (toward a degenerate end) the intersection curve is determined
        // across itself only up to noise, while every point lies on both patches. If the strict bound does not
        // fit, use a wider one: the edge stays within the measured bound of the points, which lie on both
        // faces.
        for(double tol:{2e-9,2e-8,2e-7}) {
            try { return {Arc{Arc::spline},Approximation(f,p,q,tol,kinks)}; }
            catch(const Unsupported& e) {
                if(tol>1e-7 || std::string(e.what()).find("too steep")==std::string::npos) throw;
            }
        }
        refuse("intersection branch too steep for a B-spline");
    }

    // Compute n parts with fit(i), several at the same time, and hand each to write(i, part) in order. In batches, so that
    // only some of the parts are in memory together, but enough of them that a slow one does not keep the other threads waiting.
    template<class Fit,class Write> static void fit_and_write(std::size_t n,const Fit& fit,const Write& write) {
        const std::size_t batch=threads::count()>1?32*std::size_t(threads::count()):1;
        std::vector<decltype(fit(n))> part;
        for(std::size_t begin=0;begin<n;begin+=batch) {
            part.clear();
            part.resize(std::min(batch,n-begin));
            threads::for_all(part.size(),[&](std::size_t i){part[i]=fit(begin+i);});
            for(std::size_t i=0;i<part.size();++i) write(begin+i,part[i]);
        }
    }

    List shape(const body_sweep::Shell& g) {
        List knots,edges,solids,cavities;
        std::map<int,List> parts;
        V lo=g.points.front(),hi=lo;
        for(auto p:g.points) {
            knots.push_back(node(p));
            for(int i=0;i<3;++i) {lo[i]=std::min(lo[i],p[i]);hi[i]=std::max(hi[i],p[i]);}
        }
        double scale=norm(hi-lo);
        std::vector<Approximation> pole(g.edges.size());
        std::vector<Text> freeform;
        // Fit in parallel (the functions of a swept shell may be called from several threads), then write in order.
        std::vector<const body_sweep::Face*> free_faces;
        for(auto& v:g.faces) if(v.d.type=="spline") free_faces.push_back(&v);
        fit_and_write(free_faces.size(),[&](std::size_t i){return fit_wall(*free_faces[i],scale);},
            [&](std::size_t i,const Wall& wall){freeform.push_back(sweep_wall(*free_faces[i],wall,pole));});
        auto next=freeform.begin();
        fit_and_write(g.edges.size(),[&](std::size_t i) {
            auto& e=g.edges[i];
            EdgeFit k=fit_edge(e.f,g.points[e.a],g.points[e.b],pole[i],e.kinks);
            for(V p:k.fit.poles) k.text.push_back(vector_text("CARTESIAN_POINT",p));
            return k;
        },[&](std::size_t i,const EdgeFit& k) {
            auto& e=g.edges[i];
            const V p=g.points[e.a],q=g.points[e.b];
            edges.push_back(edge(knots[e.a],knots[e.b],k.arc.type==Arc::spline?spline(k.fit,3,k.text):curve(k.arc,p,q)));
        });
        for(auto& face:g.faces) {
            List loops;
            for(auto& l:face.loops) {
                List r;
                for(int k:l) r.push_back(directed(edges[std::abs(k)-1],k>0));
                loops.push_back(loop(r,loops.empty()));
            }
            auto& d=face.d;
            Text ref;
            if(d.type=="spline") ref=*next++;
            else {
                StepSurface a{S::plane,d.c,d.axis};
                a.r=d.r;
                if(d.type=="cylinder") a.kind=S::cylinder;
                if(d.type=="sphere") {
                    a.kind=S::sphere;
                    if(face.f) {
                        auto p=face.f(.5,.5)-a.p;
                        a.z=one(cross(p,face.f(.51,.5)-face.f(.49,.5)));
                    }
                }
                if(d.type=="torus") {a.kind=S::torus;a.k=d.r;a.r=d.s;}
                if(d.type=="cone") {
                    a.kind=S::cone;
                    a.k=dmath::tan(std::abs(d.s));
                    if(d.s<0) a.z=a.z*(-1);
                }
                a.x=transverse(a.z);
                auto check=[&](V p) {
                    double e=a.error(p);
                    if(!(e<=1e-8*scale)) refuse("point off the analytic surface "+d.type);
                    fit_error=std::max(fit_error,e);
                };
                for(auto& l:face.loops) for(int id:l)
                    for(int i=0;i<=24;++i) check(g.edges[std::abs(id)-1].f(i/24.));
                if(face.f) for(int i=0;i<18;++i) for(int j=0;j<18;++j) check(face.f((i+.5)/18,(j+.5)/18));
                ref=surface(a);
            }
            parts[face.part].push_back(set("ADVANCED_FACE('',"+list(loops)+","+ref+","+yes(face.positive)+")"));
        }
        for(auto& [part,faces]:parts) {
            auto s=set("CLOSED_SHELL('',"+list(faces)+")");
            if(part<0) cavities.push_back(set("ORIENTED_CLOSED_SHELL('',*,"+s+",.T.)"));
            else if(part==0 && !cavities.empty()) solids.push_back(set("BREP_WITH_VOIDS('',"+s+","+list(cavities)+")"));
            else solids.push_back(set("MANIFOLD_SOLID_BREP('',"+s+")"));
        }
        return solids;
    }
