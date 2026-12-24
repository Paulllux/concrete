// brep-bench runner: reads the recipe, picks the route, builds the solid, writes STL/STEP and one JSON line.
#include "route/recipe.h"
#include "core/name.h"
#include "measure_json.h"
#include "route/input_check.h"
#include "solids/cut_chart.h"
#include "topology/stl.h"
#include "io/step.h"
#include "solids/revolved.h"
#include "features/output.h"
#include "features/profile_sweep.h"
#include "core/recipe_json.h"
#include "nurbs/patch.h"
#include "nurbs/nurbs.h"
#include "nurbs/spline.h"
#include "nurbs/arc_prism.h"
#include "sweep/sweep_body.h"
#include "features/sheet_metal.h"
#include "boolean/patches.h"
#include "blend/rolling_ball.h"
#include <chrono>
#include <functional>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <optional>
#include <string>
#include <vector>
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#ifdef _WIN32
#include <windows.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>
#endif

namespace {
using namespace wkern;
using Clock=std::chrono::steady_clock;
using Path=std::filesystem::path;

// An environment variable, as a path (Windows: via the wide API, so non-ASCII characters are right).
std::optional<Path> environment(const char* name) {
#ifdef _WIN32
    const std::wstring w(name,name+std::strlen(name));
    const auto n=GetEnvironmentVariableW(w.c_str(),nullptr,0);
    if (!n) return std::nullopt;
    std::wstring value(n,L'\0');
    value.resize(GetEnvironmentVariableW(w.c_str(),value.data(),n));
    return Path(value);
#else
    if (const char* value=std::getenv(name)) return std::filesystem::u8path(value);
    return std::nullopt;
#endif
}

Path runner_path() {
#ifdef _WIN32
    wchar_t path[32768];
    const auto n=GetModuleFileNameW(nullptr,path,32768);
    if (!n || n>=32768) throw Unsupported("path of the runner not found");
    return Path(path);
#elif defined(__APPLE__)
    std::string path(32768,'\0');
    auto size=std::uint32_t(path.size());
    std::error_code error;
    if (_NSGetExecutablePath(path.data(),&size)) throw Unsupported("path of the runner not found");
    const auto real=std::filesystem::canonical(path.c_str(),error);
    if (error) throw Unsupported("path of the runner not found");
    return real;
#else
    std::error_code error;
    auto path=std::filesystem::read_symlink("/proc/self/exe",error);
    if (error) throw Unsupported("path of the runner not found");
    return path;
#endif
}

std::string read(const Path& file) {
    std::ifstream in(file,std::ios::binary);
    if (!in) throw Unsupported("recipe file not found: "+file.u8string());
    return std::string(std::istreambuf_iterator<char>(in),{});
}

// Only the recipes with this name, as a JSON list: each route then reads a few hundred characters instead of
// the whole bank. Without a match the bank is unchanged (the routes then report themselves that there is no
// recipe).
std::string only_case(const std::string& bank,const std::string& name) {
    std::string out="[";
    int depth=0;
    std::size_t begin=0;
    bool hit=false,key_name=false,expected_value=false;
    for (std::size_t i=0;i<bank.size();++i) {
        const char c=bank[i];
        if (c=='"') {
            std::size_t j=i+1;
            std::string t;
            for (;j<bank.size() && bank[j]!='"';++j) {
                if (bank[j]=='\\') { t+=bank[j]; ++j; if (j>=bank.size()) break; }
                t+=bank[j];
            }
            if (j>=bank.size()) return bank;
            if (depth==2) {
                if (expected_value) { if (t==name) hit=true; expected_value=false; }
                else {
                    std::size_t k=j+1;
                    while (k<bank.size() && (bank[k]==' ' || bank[k]=='\n' || bank[k]=='\r' || bank[k]=='\t')) ++k;
                    key_name=t=="name" && k<bank.size() && bank[k]==':';
                }
            }
            i=j;
            continue;
        }
        if (c==':' && depth==2 && key_name) { expected_value=true; key_name=false; continue; }
        if (c=='{' || c=='[') {
            if (++depth==2 && c=='{') { begin=i; hit=false; }
        } else if (c=='}' || c==']') {
            if (depth==2 && c=='}' && hit) {
                if (out.size()>1) out+=',';
                out.append(bank,begin,i+1-begin);
            }
            if (--depth<0) return bank;
        } else if (depth==2 && c!=' ' && c!=',' && c!='\n' && c!='\r' && c!='\t') expected_value=false;
    }
    if (depth!=0 || out.size()==1) return bank;
    return out+"]";
}

// Where the recipes are: a folder with one file per case (<folder>/<category>/<case>.json, see tools/cases.py)
// or one recipe bank. WKERN_RECIPES points at either; without that variable the folder cases next to the
// runner's folder (its place in brep-bench), otherwise the bank in the checkout.
class RecipeSource {
public:
    RecipeSource() {
        const Path beside=runner_path().parent_path().parent_path()/"cases";  // kernels/<name>/cases in brep-bench
        if (auto p=environment("WKERN_RECIPES"); p && !p->empty()) path_=*p;
        else if (std::filesystem::is_directory(beside)) path_=beside;
        else path_=runner_path().parent_path().parent_path().parent_path().parent_path()/"proeven/kern/varianten/brepbench.json";
        map_=std::filesystem::is_directory(path_);
    }
    // The recipes with this name ("BB:<category>/<case>") as a JSON list.
    std::string case_(const std::string& name) {
        if (!map_) {
            if (bank_.empty()) bank_=read(path_);
            return only_case(bank_,name);
        }
        const auto file=path_/std::filesystem::u8path(name.substr(name.rfind(':')+1)+".json");
        return std::filesystem::exists(file) ? read(file) : "[]";
    }
private:
    Path path_;
    bool map_=false;
    std::string bank_;
};

// One answer line for the harness (SPEC 1.21): {"status":"ok",...,"valid":true,"seconds":t}.
class Answer {
public:
    Answer() { std::cout<<R"({"status":"ok")"; }
    template<class T> Answer& field(const char* key,const T& x) {
        std::cout<<",\""<<key<<"\":";
        write_number(std::cout,x);
        return *this;
    }
    template<class Faces> Answer& faces(const Faces& v) {
        std::cout<<R"(,"faces":{)";
        bool first=true;
        for (const auto& [kind,count]:v) {
            if (!first) std::cout<<",";
            first=false;
            std::cout<<quote(kind)<<":"<<count;
        }
        std::cout<<"}";
        return *this;
    }
    Answer& step_error(const std::string& reason) {
        if (!reason.empty()) std::cout<<R"(,"step_error":)"<<quote(reason);
        return *this;
    }
    void ending(double elapsed) { std::cout<<R"(,"valid":true,"seconds":)"<<elapsed<<"}\n"; }
};

// Only STEP asked for and written: the answer is then just the time.
void step_done(double elapsed) { std::cout<<R"({"status":"ok","seconds":)"<<elapsed<<"}\n"; }

void press_measurement(const revolved::Measurement& m, double elapsed, const std::string& step_error = {}) {
    Answer a;
    a.field("volume",m.volume).field("area",m.total_area).field("area_error",m.area_error);
    if (!m.without_shape)
        a.field("centroid",m.centroid).field("inertia",m.inertia)
         .field("centroid_error",m.error_centroid).field("inertia_error",m.error_inertia);
    std::vector<std::pair<const char*,std::size_t>> faces;
    for (auto [name,n]:{std::pair<const char*,std::size_t>{"cone",m.faces_cone},{"cylinder",m.faces_cylinder},
                        {"plane",m.faces_face},{"sphere",m.faces_sphere},{"torus",m.faces_torus}})
        if (n) faces.emplace_back(name,n);
    a.faces(faces).step_error(step_error).ending(elapsed);
}

// Solid of revolution with circular edges: its own exact route in the meridian plane.
bool revolved_route(const revolved::Command& o, const SweepRecipe& sweep_op,
                     const std::string& stl, const std::string& step,
                     bool with_step, const std::function<double()>& time) {
    std::shared_ptr<const revolved::Solid> l;
    try { l = revolved::build(o); }
    catch (const Unsupported&) { return false; }
    if (!l) return false;
    // If the STEP writer refuses, our own measurement with the STL is the answer (SPEC: step_error). A partial
    // revolution gets STEP and a fine mesh from the sweep model.
    const bool part=sweep_op && sweep_op->kind=="arc" && sweep_op->end_profile.empty();
    std::string step_error;
    if (with_step) {
        try {
            try { revolved::write_step(*l,step); }
            catch (const Unsupported&) {
                if (!part) throw;
                auto m=sweep::arc_model(*sweep_op);
                feat::step(feat::Skin(m),step);
            }
            step_done(time());
            return true;
        } catch (const Unsupported& e) { step_error=e.what(); std::remove(step.c_str()); }
    }
    const auto m=revolved::measure(*l);
    Mesh fine;
    if (part) {
        try { fine=feat::Skin(sweep::arc_model(*sweep_op)).mesh(true); }
        catch (const Unsupported&) {} // other loops stay with the revolved edge
    }
    if (fine.triangles.empty()) revolved::write_stl(*l,stl,m.volume);
    else write_stl(fine,stl,m.volume);
    press_measurement(m,time(),step_error);
    return true;
}

// Closed-form routes from the revolved edge (bent prism, ellipsoid, box with cavity, quadric ...): their own
// measurement and mesh, without STEP (the step reason says why).
template <class Make>
bool shape_route(Make make, const revolved::Command& o, const std::string& stl, const char* step_reason,
                const std::function<double()>& time) {
    auto k = make(o);
    if (!k) return false;
    const auto m=revolved::measure(*k);
    revolved::write_stl(*k,stl,m.volume);
    press_measurement(m,time(),step_reason);
    return true;
}

void write_model(const feat::Model& m,const Mesh& mesh,const std::string& stl,const std::string& step,
                   bool with_step,const std::function<double()>& time,const sweep::Recipe* o=nullptr,
                   std::string step_error={}) {
    const double v=feat::filleted(m.volume),a=feat::filleted(m.area);
    if(!(v>0 && a>0 && std::isfinite(v) && std::isfinite(a))) throw Unsupported("empty bound after the operation");
    if(with_step){
        const feat::Skin skin(m);
        try {
            feat::step(skin,step);
            step_done(time());
            return;
        } catch (const Unsupported& e) { step_error=e.what(); std::remove(step.c_str()); }
        // The writer declined: the own measure and mesh are the answer (SPEC: step_error). A sweep makes its mesh apart.
        if(o){
            const auto l=sweep::build(*o,false);
            write_model(l.model,l.mesh,stl,step,false,time,o,step_error);
            return;
        }
    }
    write_stl_or_text(mesh.triangles.empty()?feat::Skin(m).mesh():mesh,stl,v);
    std::map<std::string,std::size_t> faces;
    if(o && o->kind=="helix"){
        // The helix samples the lateral and the caps directly.
        faces["other"]=1;
        faces[o->ending=="sphere"?"sphere":"plane"]=2;
    }
    for(auto& f:m.pieces){
        auto& t=f.type;
        ++faces[t=="roof_sphere"?"sphere":t=="roof_cylinder"?"cylinder":
                  t=="plane"||t=="sphere"||t=="cylinder"||t=="cone"||t=="torus"?t:"other"];
    }
    Answer().field("volume",v).field("area",a).field("area_error",std::nextafter(a,INFINITY)-a)
              .faces(faces).step_error(step_error).ending(time());
}

// The route of a case, beforehand and off the clock: every special route takes a case only when its first
// operation carries that route's name. An unknown name (or an unreadable recipe) makes every route try.
class Route {
    std::string first;
    bool known=false;
public:
    Route(const std::string& bank,const std::string& name) {
        try {
            auto list=parameters::Reader{bank}.value();
            for (const auto& g:list.a) {
                const auto* id=g.field("name");
                const auto* ops=g.field("ops");
                if (!id || id->s!=name || !ops || ops->a.empty() || ops->a.front().a.empty()) continue;
                first=ops->a.front().a.front().s;
                break;
            }
        } catch (const std::exception&) { first.clear(); }
        for (const char* r:{"base","nurbs","spline11","swept","sheet_metal","missing","patches","round"})
            known=known || first==r;
    }
    bool has(const char* r) const {return first==r;}
    bool takes(const char* route) const { return !known || first==route; }
};

const char* type(const BRep& b,const Face& f) {
    if (!b.freeform) {
        auto k=f.surface.axis;
        return k==3 || k>=5?"cylinder":"plane";
    }
    const auto& g=*b.freeform;
    if (g.polytope) return "plane";
    Id i=f.surface.definition;
    if (g.cut_bound) {
        switch (g.cut_bound->model.d.at(i).shape) {
        case Shape::box: return "plane";
        case Shape::sphere: return "sphere";
        case Shape::cyl: return "cylinder";
        case Shape::cone: return "cone";
        default: return "other";
        }
    }
    switch (g.surfaces.at(i).kind) {
    case algebra::Kind::plane: return "plane";
    case algebra::Kind::cylinder: return "cylinder";
    case algebra::Kind::cone: return "cone";
    case algebra::Kind::sphere: return "sphere";
    case algebra::Kind::torus: return "torus";
    default: return "other";
    }
}
}

int run_main(int argc,const std::vector<std::string>& argv) {
    using namespace wkern;
    if (argc==2 && argv[1]=="--version") {
        std::cout<<KERNEL_NAME " 14.3 (brep-bench 1.23)\n";
        return 0;
    }
    std::cout<<std::setprecision(17);
    auto begin=Clock::now();
    auto time=[&]{return std::chrono::duration<double>(Clock::now()-begin).count();};
    try {
        if (argc!=3 && argc!=4)
            throw Unsupported("usage: wkern_brepbench.exe CASE OUT.stl [OUT.step]");
        const auto name="BB:"+argv[1];
        RecipeSource recipes;
        auto bank=recipes.case_(name);
        // Parametrised case: fill the numbers from BREP_BENCH_PARAMS into the recipe (only when the recipe has
        // a "parameters" block; quick text test first).
        std::string params;
        bool with_params=false;
        if (auto p=environment("BREP_BENCH_PARAMS"); p && !p->empty()) {
            params=p->u8string();
            with_params=true;
        }
        {
            const auto k=bank.find("\"name\": \""+name+"\"");
            bool has=false;
            if (k!=std::string::npos) {
                const auto next=bank.find("\"name\":",k+8);
                has=bank.substr(k,next==std::string::npos?std::string::npos:next-k).find("\"parameters\"")!=std::string::npos;
            }
            if (has) {
                bank=parameters::substitute(bank,name,params,[](const std::string& r){ throw Unsupported(r); });
                with_params=false;
            }
        }
        FeatRecipe extra;
        SweepRecipe sweep_op;
        auto make=find_recipe(bank,name,&extra,&sweep_op);
        auto revolution=revolved::find(bank,name);
        const Route route(bank,name);
        auto stl=argv[2],step=argc==4?argv[3]:std::string{};
        begin=Clock::now();
        if (!make) throw Unsupported("no recipe for this case");
        if (with_params)
            throw Unsupported("fixed recipes only, no parameter substitution");
        const bool with_step=argc==4;
        auto write_free=[&](const nurbs::Solid& g) {
            if (environment("WKERN_CHECK_FACE"))
                std::cerr<<"deviation_mm "<<std::setprecision(17)<<g.deviation<<'\n';
            if (with_step) {
                write_step(g,step);
                step_done(time());
            } else {
                auto b=g.measure_and_triangulate();
                write_stl(b.mesh,stl,b.m.v);
                Answer().field("volume",b.m.v).field("area",b.m.a)
                          .faces(b.faces).ending(time());
            }
        };
        if (route.takes("nurbs") && bank.find("\"nurbs\"")!=std::string::npos) {
            auto list=parameters::Reader{bank}.value();
            if (auto* ops=parameters::route_ops(list,name,"nurbs")) {
                write_free(nurbs::make(*ops));
                return 0;
            }
        }
        if (route.has("round")) {
            auto list=parameters::Reader{bank}.value();
            auto* ops=parameters::route_ops(list,name,"round");
            if (!ops) throw Unsupported("invalid round recipe");
            write_free(rolling_ball::build_route(*ops));
            return 0;
        }
        if (revolution) {
            auto shape=[&](auto make,const char* reason){
                return shape_route(make,*revolution,stl,with_step?reason:"",time);
            };
            const char* closed="STEP: closed-form shape, no writer yet";
            if (auto bp=revolved::arc_prism(*revolution))
                if (auto g=nurbs::arc_prism(revolved::shape(*bp))) { write_free(*g); return 0; }
            if (shape(revolved::curved_prism,"STEP: bent prism not yet") || shape(revolved::ellipsoid,closed) ||
                shape(revolved::box_cavity,closed) || shape(revolved::saddle_drum,closed) ||
                shape(revolved::villarceau,closed) || shape(revolved::arc_prism,closed) ||
                shape(revolved::quadric,"STEP: quadric of revolution not yet") ||
                revolved_route(*revolution,sweep_op,stl,step,with_step,time))
                return 0;
        }
        if (sweep_op) {
            auto l=sweep::build(*sweep_op,with_step);
            write_model(l.model,l.mesh,stl,step,with_step,time,sweep_op.get());
            return 0;
        }
        if (extra) if (auto model=feat::build_operation(extra())) {
            write_model(*model,{},stl,step,with_step,time);
            return 0;
        }
        if (route.takes("spline11")) if (auto o=spline11::find(bank,name)) {
            if (o->kind=="loft" || o->kind=="normal" || o->kind=="revolve_z" ||
                (o->kind=="prism" && !o->sizes.count("fillet") && !o->sizes.count("chamfer"))) {
                write_free(nurbs::make(*o));
                return 0;
            }
            auto m=spline11::build(*o);
            write_stl(m.mesh,stl,m.volume);
            Answer().field("volume",m.volume).field("area",m.total_area).field("area_error",m.error)
                      .faces(std::map<std::string,std::size_t>{{"other",m.remaining},{"plane",m.face}})
                      .step_error(with_step?"STEP not supported for this free form":"").ending(time());
            return 0;
        }
        if (route.has("swept")) {
            auto g=body_sweep::read_json(bank);
            auto ops=g[0].field("ops");
            if(!ops || ops->size()!=1 || (*ops)[0].size()!=2) throw Unsupported("invalid sweep recipe");
            auto s=body_sweep::sweep((*ops)[0][1]);
            if(with_step) {
                double error=write_step(s,step);
                if(environment("WKERN_SWEEP_CHECK")) std::cerr<<std::setprecision(12)<<error<<" "<<s.faces.size()<<"\n";
                step_done(time());
            } else {
                auto m=body_sweep::measure(s);
                write_thin_stl(body_sweep::mesh(s),stl,m.volume);
                std::map<std::string,std::size_t> faces;
                for(auto& v:s.faces) ++faces[v.d.type=="spline"?"other":v.d.type];
                Answer().field("volume",m.volume).field("area",m.area).faces(faces).ending(time());
            }
            return 0;
        }
        // A recipe that names the missing operation: the kernel refuses with that reason.
        if (route.has("missing")) {
            auto list=parameters::Reader{bank}.value();
            auto* ops=parameters::route_ops(list,name,"missing");
            if (!ops || ops->a[0].a.size()!=2 || ops->a[0].a[1].kind!='"') throw Unsupported("invalid refusal");
            throw Unsupported("missing operation: "+ops->a[0].a[1].s);
        }
        if (route.has("patches")) {
            auto list=parameters::Reader{bank}.value();
            auto* ops=parameters::route_ops(list,name,"patches");
            if (!ops) throw Unsupported("invalid patches recipe");
            write_free(patches::build(*ops));
            return 0;
        }
        if (route.has("sheet_metal")) {
            auto list=parameters::Reader{bank}.value();
            auto* ops=parameters::route_ops(list,name,"sheet_metal");
            if (!ops || ops->a.size()!=1 || ops->a[0].a.size()!=2) throw Unsupported("invalid sheet metal recipe");
            write_model(sheet_metal::build(ops->a[0].a[1]),{},stl,step,with_step,time);
            return 0;
        }
        auto ops=make();
        auto b=build_for_export(ops);
        // A skipped edge or face choice gives another solid than asked for. Refuse then instead of silently
        // going on.
        if (!b.ignored.empty())
            throw Unsupported("choice skipped: "+b.ignored.front().reason);
        // SPEC 1.21. No SIGSTOP on Windows. The STEP run ends at the writer. The separate measurement route is
        // also the fallback.
        std::string message;
        if (with_step) {
            try {
                write_step(b,step);
                step_done(time());
                return 0;
            } catch (const Unsupported& e) { message=e.what(); }
        }
        auto result=measure(b);
        std::map<std::string,std::size_t> faces;
        for (auto& f:b.faces) ++faces[type(b,f)];
        write_stl_or_text(triangulate_stl(b),stl,result.volume.value());
        const auto elapsed=time();
        Answer a;
        std::cout<<",";
        measure_json(std::cout,result.volume,result);
        a.faces(faces).step_error(message).ending(elapsed);
    } catch (const std::exception& e) {
        const auto elapsed=time();
        std::cout<<R"({"status":"refused","reason":)"<<quote(e.what())
                 <<R"(,"seconds":)"<<elapsed<<"}\n";
    }
    return 0;
}

#ifdef _WIN32
int wmain(int argc,wchar_t** argv) {
    std::vector<std::string> a;
    for (int i=0;i<argc;++i) a.push_back(Path(argv[i]).u8string());
    return run_main(argc,a);
}
#else
int main(int argc,char** argv) { return run_main(argc,std::vector<std::string>(argv,argv+argc)); }
#endif
