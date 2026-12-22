#pragma once
// A synthetic precast project of n elements, for the stress test (tests/stress_test.cpp) and the project test
// (tests/project_test.cpp). Everything follows from n and a fixed seed: the same n, the same project.
//
//   culverts  rows of twenty, end to end (touching); part straight, part turned a quarter, every fifth row
//             30 degrees oblique (shared frame); a fraction with its own length (unique shapes)
//   walls     rows of ten panels side by side (touching), with a window opening
//   columns   a grid, with beams on top (touching) lying end to end
//   manholes  with two openings, haunches and chamfer; part rotated 30 degrees
//   pipes     per group a wall with a wide window (no chamfer) and three tubes through it: free, through the
//             wall (overlap), on the sill (touching)
#ifndef STRESS_WITHOUT_PROJECT
#include "project.h" // without: the caller defines concrete::Placement itself (measurement with Model only)
#endif

#include <cstdint>
#include <string>
#include <vector>

namespace stress {

inline std::string culvert_json(double B,double H,double wall,double L,bool hole,bool opening) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    std::string ops=
        "[\"basis\",[\"box\",[0,0,0],[\"=B+2*wand\",\"=L\",\"=H+2*wand\"]]],"
        "[\"min\",[\"box\",[\"=wand\",-10,\"=wand\"],[\"=B\",\"=L+20\",\"=H\"]]]";
    std::string tree="{\"naam\":\"koker\"},{\"naam\":\"opening\"}";
    if (hole) {
        ops+=",[\"min\",[\"cyl\",[\"=wand+B/2\",\"=L/2\",\"=wand+H-10\"],150,\"=wand+20\",\"z\"]]";
        tree+=",{\"naam\":\"gat\"}";
    }
    if (opening) {
        ops+=",[\"min\",[\"box\",[\"=wand+100\",\"=L/2-150\",\"=H+2*wand-50\"],[300,300,60]]]";
        tree+=",{\"naam\":\"sparing\"}";
    }
    ops+=",[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},\"=vout\"]";
    tree+=",{\"naam\":\"vouten\",\"verwijzingen\":[\"opening/*|opening/*\"]}";
    ops+=",[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},20]";
    tree+=",{\"naam\":\"kant\",\"verwijzingen\":[\"koker/boven|koker/links\",\"koker/boven|koker/rechts\"]}";
    return "{\"naam\":\"koker\",\"parameters\":{\"B\":"+g(B)+",\"H\":"+g(H)+",\"wand\":"+g(wall)+",\"L\":"+g(L)+
           ",\"vout\":150},\"ops\":["+ops+"],\"boom\":["+tree+"],\"bereik\":{\"L\":[300,5000],\"vout\":[50,300]}}";
}

inline std::string wall_json(double L,double D,double H,double rx,double rz,double rb,double rh) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"wand\",\"parameters\":{\"L\":"+g(L)+",\"D\":"+g(D)+",\"H\":"+g(H)+",\"rx\":"+g(rx)+",\"rz\":"+g(rz)+
           ",\"rb\":"+g(rb)+",\"rh\":"+g(rh)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=D\",\"=H\"]]],"
           "[\"min\",[\"box\",[\"=rx\",-10,\"=rz\"],[\"=rb\",\"=D+20\",\"=rh\"]]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},15]],"
           "\"boom\":[{\"naam\":\"wand\"},{\"naam\":\"raam\"},{\"naam\":\"kant\",\"verwijzingen\":"
           "[\"wand/links|wand/voor\",\"wand/achter|wand/links\",\"wand/rechts|wand/voor\",\"wand/achter|wand/rechts\"]}],"
           "\"bereik\":{\"L\":[500,8000]}}";
}

inline std::string column_json(double a,double H) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"kolom\",\"parameters\":{\"a\":"+g(a)+",\"H\":"+g(H)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=a\",\"=a\",\"=H\"]]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},20]],"
           "\"boom\":[{\"naam\":\"kolom\"},{\"naam\":\"kant\",\"verwijzingen\":"
           "[\"kolom/links|kolom/voor\",\"kolom/achter|kolom/links\",\"kolom/rechts|kolom/voor\",\"kolom/achter|kolom/rechts\"]}],"
           "\"bereik\":{\"H\":[1000,8000]}}";
}

inline std::string beam_json(double L,double b,double h) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"balk\",\"parameters\":{\"L\":"+g(L)+",\"b\":"+g(b)+",\"h\":"+g(h)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=b\",\"=h\"]]],"
           "[\"min\",[\"box\",[\"=L/2-200\",-10,\"=h-80\"],[400,\"=b+20\",100]]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},15]],"
           "\"boom\":[{\"naam\":\"balk\"},{\"naam\":\"nok\"},{\"naam\":\"kant\",\"verwijzingen\":"
           "[\"balk/onder|balk/voor\",\"balk/achter|balk/onder\"]}],"
           "\"bereik\":{\"L\":[1000,12000]}}";
}

inline std::string manhole_json() {
    return "{\"naam\":\"put\",\"parameters\":{\"L\":2000,\"B\":1500,\"H\":1800,\"wand\":150,\"bodem\":150,\"r1\":250,\"z1\":900,"
           "\"r2\":200,\"z2\":900,\"schuin\":30,\"vout\":100},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=B\",\"=H\"]]],"
           "[\"min\",[\"box\",[\"=wand\",\"=wand\",\"=bodem\"],[\"=L-2*wand\",\"=B-2*wand\",\"=H\"]]],"
           "[\"min\",[\"cyl\",[-10,\"=B/2\",\"=z1\"],\"=r1\",\"=wand+20\",\"x\"]],"
           "[\"min\",[\"cyl\",[\"=L/2\",-10,\"=z2\"],\"=r2\",\"=wand+20\",\"y\"]],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},\"=schuin\"],"
           "[\"afschuin\",{\"soort\":\"randen\",\"lijst\":[]},\"=vout\"]],"
           "\"boom\":[{\"naam\":\"put\"},{\"naam\":\"binnen\"},{\"naam\":\"gat1\"},{\"naam\":\"gat2\"},"
           "{\"naam\":\"schuin\",\"verwijzingen\":[\"put/boven|put/voor\",\"put/achter|put/boven\",\"put/boven|put/links\",\"put/boven|put/rechts\"]},"
           "{\"naam\":\"vout\",\"verwijzingen\":[\"binnen/onder|binnen/voor\",\"binnen/achter|binnen/onder\",\"binnen/links|binnen/onder\",\"binnen/onder|binnen/rechts\"]}],"
           "\"bereik\":{\"L\":[800,6000],\"B\":[800,6000],\"H\":[500,5000]}}";
}

// A wall panel without chamfer (for the groups with pipes): basis min window.
inline std::string wall_smooth_json(double L,double D,double H,double rx,double rz,double rb,double rh) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"wand\",\"parameters\":{\"L\":"+g(L)+",\"D\":"+g(D)+",\"H\":"+g(H)+",\"rx\":"+g(rx)+",\"rz\":"+g(rz)+
           ",\"rb\":"+g(rb)+",\"rh\":"+g(rh)+"},\"ops\":["
           "[\"basis\",[\"box\",[0,0,0],[\"=L\",\"=D\",\"=H\"]]],"
           "[\"min\",[\"box\",[\"=rx\",-10,\"=rz\"],[\"=rb\",\"=D+20\",\"=rh\"]]]],"
           "\"boom\":[{\"naam\":\"wand\"},{\"naam\":\"raam\"}],\"bereik\":{\"L\":[500,8000]}}";
}

inline std::string pipe_json(double r,double wall,double L) {
    auto g=[](double x) { std::string s=std::to_string(x); s.erase(s.find_last_not_of('0')+1); if (s.back()=='.') s.pop_back(); return s; };
    return "{\"naam\":\"leiding\",\"parameters\":{\"r\":"+g(r)+",\"wand\":"+g(wall)+",\"L\":"+g(L)+"},\"ops\":["
           "[\"basis\",[\"cyl\",[0,0,0],\"=r\",\"=L\",\"y\"]],"
           "[\"min\",[\"cyl\",[0,-10,0],\"=r-wand\",\"=L+20\",\"y\"]]],"
           "\"boom\":[{\"naam\":\"buis\"},{\"naam\":\"boring\"}]}";
}

// Fixed pseudo-randomness (the same sequence on every platform).
struct Random {
    std::uint64_t s;
    explicit Random(std::uint64_t z):s(z*2654435761ull+1) {}
    std::uint64_t next() { s=s*6364136223846793005ull+1442695040888963407ull; return s>>33; }
    double part() { return double(next()%1000000)/1000000.0; }
};

struct Options { int n=1000; double distinct=0.1; };

// Builds the project; returns the number of elements per kind group in the order culvert, wall, column+beam,
// manhole, pipe. Proj: concrete::Project, or anything with the same kind(), place() and set_parameter().
template<class Proj> std::vector<int> make(Proj& p,const Options& o) {
    using namespace concrete;
    const int n=o.n;
    const int n_culvert=n*40/100,n_wall=n*25/100,n_kb=n*24/100,n_manhole=n*8/100;
    const int n_pipe=n-n_culvert-n_wall-n_kb-n_manhole;
    const double culverts[4][3]={{2000,1500,200},{2500,2000,250},{1500,1000,200},{3000,2000,300}};
    for (int i=0;i<4;++i)
        p.kind("koker"+std::to_string(i+1),Model::read(culvert_json(culverts[i][0],culverts[i][1],culverts[i][2],1000,i%2==1,i>=2)));
    const double walls[6][7]={{3000,200,2800,1000,1000,1000,800},{2400,200,2800,700,900,900,1200},
                               {3600,250,3000,1200,1000,1200,900},{3000,200,3000,300,800,600,1500},
                               {2000,180,2600,600,900,800,800},{4000,250,3200,1500,1000,1000,1000}};
    for (int i=0;i<6;++i) {
        const auto& w=walls[i];
        p.kind("wand"+std::to_string(i+1),Model::read(wall_json(w[0],w[1],w[2],w[3],w[4],w[5],w[6])));
    }
    p.kind("kolom",Model::read(column_json(400,3000)));
    p.kind("balk",Model::read(beam_json(6000,400,600)));
    p.kind("put",Model::read(manhole_json()));
    p.kind("leiding",Model::read(pipe_json(300,40,1200)));
    p.kind("wand_glad",Model::read(wall_smooth_json(3000,200,2800,500,1000,2000,800)));
    Random t(12345);
    auto nm=[](const char* s,int i) { return std::string(s)+std::to_string(i); };

    // Culverts: rows of twenty along y in the frame of the row (world = rotation(x + translation)), end to end.
    // Straight rows at x >= 0, quarter-turn rows at x < 0 (along -x), oblique rows (30 degrees) far away.
    int k=0;
    for (int row=0;k<n_culvert;++row) {
        const int kind=row%4;
        double y=0;
        Placement pl;
        double x0=row*6000.0,y0=0;
        if (row%5==4) { pl.axis={0,0,1}; pl.degrees=30; x0+=200000; }
        else if (row%2==1) { pl.axis={0,0,1}; pl.degrees=90; y0=100; }
        for (int j=0;j<20 && k<n_culvert;++j,++k) {
            double L=1000;
            const bool own=t.part()<o.distinct;
            if (own) L=1000+double(t.next()%2000)/2; // own length on the half mm
            pl.translation={x0,y0+y,0};
            const std::string e=nm("k",k);
            p.place(e,"koker"+std::to_string(kind+1),pl);
            if (own) p.set_parameter(e,"L",L);
            y+=L;
        }
    }
    // Walls: rows of ten side by side along x, far from the culverts.
    int w=0;
    for (int row=0;w<n_wall;++row) {
        const int kind=row%6;
        double x=0;
        Placement pl;
        // Quarter-turn rows: panels flat against each other (stacked) at x < 0.
        const bool quarter=row%3==2;
        if (quarter) { pl.axis={0,0,1}; pl.degrees=90; }
        for (int j=0;j<10 && w<n_wall;++j,++w) {
            const double y0=-20000.0-row*5000.0;
            pl.translation=quarter?P{y0,100+x,0}:P{x,y0,0};
            p.place(nm("w",w),"wand"+std::to_string(kind+1),pl);
            x+=quarter?walls[kind][1]:walls[kind][0];
        }
    }
    // Columns in a grid with beams on top: every beam rests on two half column heads, the beams end to end.
    int kb=0,col=0,beam=0;
    for (int row=0;kb<n_kb;++row) {
        const double y0=60000.0+row*8000.0;
        for (int j=0;j<12 && kb<n_kb;++j) {
            const double x0=j*6000.0;
            Placement pl;
            pl.translation={x0,y0,0};
            p.place(nm("kol",col++),"kolom",pl);
            ++kb;
            if (j<11 && kb<n_kb) {
                pl.translation={x0+200,y0,3000};
                p.place(nm("balk",beam++),"balk",pl);
                ++kb;
            }
        }
    }
    // Manholes: in rows; every third rotated 30 degrees (shared frame), far from the rest.
    for (int i=0;i<n_manhole;++i) {
        Placement pl;
        pl.translation={-150000.0-(i%10)*4000.0,(i/10)*4000.0,0};
        if (i%3==2) { pl.axis={0,0,1}; pl.degrees=30; pl.translation.x-=300000; pl.translation.y-=300000; }
        p.place(nm("put",i),"put",pl);
    }
    // Pipes: groups of a wall with a window (x 1000..2000, z 1000..1800) and tubes along y through it.
    int l=0,g=0;
    while (l<n_pipe) {
        const double X=100000.0+g*5000.0,Y=-60000.0;
        p.place(nm("lw",g),"wand_glad",{{X,Y,0}});
        ++l;
        // Window x 500..2500, z 1000..1800. Axis (x, z) and radius 300: through the window, the wall, on the
        // sill.
        const double tubes[3][2]={{1100,1400},{250,1400},{1900,1300}};
        for (int j=0;j<3 && l<n_pipe;++j,++l)
            p.place(nm("lei",l),"leiding",{{X+tubes[j][0],Y-500,tubes[j][1]}});
        ++g;
    }
    return {n_culvert,n_wall,n_kb,n_manhole,n_pipe};
}

} // namespace stress
