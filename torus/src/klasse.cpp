// Exact classification of a ring torus against a plane, sphere, cylinder, cone or torus.
#include "torus.h"
#include "filter.h"
#include <algorithm>
#include <cmath>
#include <type_traits>

namespace revolution {
namespace {
using algebra::Poly;
using algebra::filter::Interval;
using T = Type;

template<class G> using V = std::array<G,3>;
template<class G> G kw(const G& x) { return x*x; }
template<class G> V<G> vector_of(Vector a) { return {G(a[0]),G(a[1]),G(a[2])}; }
template<class G> V<G> mul(const V<G>& a,const G& b) { return {a[0]*b,a[1]*b,a[2]*b}; }
template<class G> V<G> min(const V<G>& a,const V<G>& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
}
template<class G> G dot(const V<G>& a,const V<G>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
template<class G> V<G> cross(const V<G>& a,const V<G>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
template<class G> G norm(const V<G>& a) { return dot(a,a); }

// The signs are of the minimum and maximum of distance² - threshold².
struct Range { int low, high, touch; };

// Only for discriminant zero. With an odd multiplicity both signs occur. Every multiple real root is a
// stationary contact.
Range multiple(const Poly& p, int middle) {
    int touch = 0;
    bool swap_ends = false;
    for (const auto& x : algebra::isolate(p)) {
        int ordering = 1;
        auto d = derivative(p);
        while (!sign(d,x)) {
            ++ordering;
            d = derivative(d);
        }
        swap_ends |= (ordering % 2 != 0);
        touch += (ordering > 1);
    }
    if (swap_ends) return {-1,1,touch};
    if (!touch) return {middle,middle,0};
    return middle < 0 ? Range{-1,0,touch} : Range{0,1,touch};
}

template<class G> struct Check {
    const V<G> c,n;
    const G N,D,R,r;
    bool decided = true;

    explicit Check(const Torus& a)
      : c(vector_of<G>(a.p)), n(vector_of<G>(a.axis)), N(norm(n)),
        D(G(a.R.n)*G(a.r.n)), R(G(a.R.t)*G(a.r.n)), r(G(a.r.t)*G(a.R.n)) {}

    int sign_of(const G& x) {
        int s = x.sign();
        if constexpr (std::is_same_v<G,Interval>) {
            // Zero in an enclosed interval is never proof of equality.
            if (!s || !std::isfinite(x.l) || !std::isfinite(x.h)) decided = false;
        }
        return s;
    }
    // a+b√m, m strictly positive.
    int sum(const G& a,const G& b,const G& m) {
        int i = sign_of(a), j = sign_of(b);
        if (!i || !j || i==j) return i ? i : j;
        return i*sign_of(kw(a)-kw(b)*m);
    }

    T face(const Surface& b) {
        auto u = vector_of<G>(b.axis);
        G B = norm(u), K = norm(cross(n,u));
        G X = N*kw(D*(G(b.d)-dot(u,c))), Y = kw(R)*K, Z = kw(r)*N*B;
        if (!sign_of(K)) {
            int s = sign_of(X-Z);
            return s > 0 ? T::empty : s < 0 ? T::two_circles : T::tangent_circle;
        }
        G J = X-Y-Z;
        int p = sign_of(kw(J)-G(4)*Y*Z);
        if (p < 0) return T::one_loop;
        if (sign_of(J) > 0) return p ? T::empty : T::touch_point;
        if (!sign_of(X)) {
            if (!p) return T::villarceau;
            if (!sign_of(dot(n,u))) return T::two_circles;
        }
        return p ? T::two_loops : T::node;
    }

    T sphere(const V<G>& v,const G& s) {
        G K = norm(cross(n,v));
        G A = N*(norm(v)+kw(R));
        G U = A-N*kw(s+r), L = A-N*kw(s-r);
        if (!sign_of(K)) {
            int i = sign_of(U), j = sign_of(L);
            if (i > 0 || j < 0) return T::empty;
            return !i || !j ? T::tangent_circle : T::two_circles;
        }
        G B = G(2)*R;
        int i = sum(U,G(0)-B,N*K), j = sum(L,G(0)-B,N*K), k = sign_of(s-r);
        if (i > 0 || (k < 0 && j < 0)) return T::empty;
        if (!i || (k < 0 && !j)) return T::touch_point;
        if (!k && !j) return T::tangent_circle;
        if (k > 0) {
            int m = sum(L,B,N*K);
            if (m <= 0) return m ? T::empty : T::touch_point;
        }
        // The two saddle values are the largest distance on the near meridian and the smallest distance on the
        // far meridian.
        int a = k > 0 ? j : 1, b = sum(U,B,N*K);
        if (!a && !b) return T::villarceau;
        if (!a || !b) return T::node;
        // The sphere center lies on both tangents to the core circle.
        if (k>0 && !sign_of(norm(v)+kw(r)-kw(R)-kw(s)) && !sign_of(dot(n,v)))
            return T::two_circles;
        return a==b ? T::one_loop : T::two_loops;
    }

    T parallel(const V<G>& v,const G& s) {
        G K = norm(cross(n,v)), u = R-r, w = R+r;
        if (!sign_of(K)) {
            int i = sign_of(s-u), j = sign_of(s-w);
            if (i < 0 || j > 0) return T::empty;
            return !i || !j ? T::tangent_circle : T::two_circles;
        }
        // Radius range of the projected cylinder circle [|d-s|,d+s].
        auto small = [&](const G& h) {
            int i = sign_of(K-N*kw(s+h));
            if (i>=0) return i;
            return sign_of(s-h)>0 ? -sign_of(K-N*kw(s-h)) : -1;
        };
        auto large = [&](const G& h) {
            return sign_of(s-h)>0 ? 1 : sign_of(K-N*kw(s-h));
        };
        int i = small(w), j = large(u);
        if (i>0 || j<0) return T::empty;
        if (!i || !j) return T::touch_point;
        int a = small(u), b = large(w);
        if (!a && !b) return T::two_knots;
        if (!a || !b) return T::node;
        return a==b ? T::one_loop : T::two_loops;
    }

    Range range(const G& K,const G& L,const G& M,const G& U) {
        // N K x² + K y² = R², distance equation U+Lx-K²x²+My = 0.
        G S = kw(K);
        if (!sign_of(M)) {
            G f = (N*U-K*kw(R))*K, g = L*R;
            int i = sum(f,g,N*K), j = sum(f,G(0)-g,N*K);
            int h = (std::max)(i,j), touch = (!i)+(!j);
            if (sign_of(N*K*kw(L)-G(4)*kw(S)*kw(R)) < 0) {
                h = sign_of(G(4)*S*U+kw(L));
                if (!h) touch += 2;
            }
            return {(std::min)(i,j),h,touch};
        }
        // Elimination of y. Real zeros lift uniquely.
        G a = K*kw(S), b = G(-2)*K*S*L, c2 = K*(kw(L)-G(2)*S*U+N*kw(M)),
          d = G(2)*K*L*U, e = K*kw(U)-kw(M)*kw(R);
        G I = G(12)*a*e-G(3)*b*d+kw(c2);
        G J = G(72)*a*c2*e+G(9)*b*c2*d-G(27)*a*kw(d)-G(27)*kw(b)*e-G(2)*kw(c2)*c2;
        int disc = sign_of(G(4)*kw(I)*I-kw(J));
        if (!disc) {
            if constexpr (std::is_same_v<G,BigInt>)
                return multiple(Poly(std::vector<BigInt>{e,d,c2,b,a}),U.sign());
            return {0,0,0};
        }
        if (disc < 0) return {-1,1,0};
        // Positive discriminant. Four real roots exactly when the reduced quartic z⁴+pz²+qz+t satisfies p<0,
        // 4t<p².
        if (sign_of(G(8)*a*c2-G(3)*kw(b)) < 0 &&
            sign_of(G(64)*kw(a)*a*e-G(16)*kw(a)*kw(c2)+G(16)*a*kw(b)*c2
                    -G(16)*kw(a)*b*d-G(3)*kw(kw(b))) < 0)
            return {-1,1,0};
        int i = sign_of(U);
        return {i,i,0};
    }

    T cylinder(const V<G>& v,const V<G>& b,const G& s) {
        V<G> w = cross(n,b);
        G K = norm(w);
        if (!sign_of(K)) return parallel(v,s);
        G B = norm(b), j = dot(v,b);
        V<G> u = min(mul(b,N),mul(n,dot(n,b)));
        G L = G(2)*(B*dot(v,u)-j*K), M = G(2)*B*dot(v,w);
        auto bound = [&](const G& d) {
            return range(K,L,M,B*(norm(v)+kw(R)-kw(d))-kw(j));
        };
        auto outer = bound(s+r);
        if (outer.low>0) return T::empty;
        if (!outer.low) return outer.touch==1 ? T::touch_point : T::touch_points;
        auto inner = bound(s-r);
        if (sign_of(s-r)>0) {
            if (inner.high<0) return T::empty;
            if (!inner.high) return inner.touch==1 ? T::touch_point : T::touch_points;
        }
        return outer.touch || inner.touch ? T::touch_case : T::general;
    }

    T second(const Torus& b) {
        V<G> v = min(c,vector_of<G>(b.p));
        if (sign_of(norm(cross(n,vector_of<G>(b.axis)))) || sign_of(norm(cross(n,v))))
            return T::unsupported;
        G E = G(b.R.n)*G(b.r.n), U = G(b.R.t)*G(b.r.n), s = G(b.r.t)*G(b.R.n);
        G A = kw(D*E)*norm(v)+kw(R*E-U*D);
        int i = sign_of(A-kw(r*E+s*D)), j = sign_of(A-kw(r*E-s*D));
        if (i>0 || j<0) return T::empty;
        if (!j && !sign_of(A)) return T::together;
        return !i || !j ? T::tangent_circle : T::two_circles;
    }

    T cone(const Cone& b) {
        auto u = vector_of<G>(b.axis), v = mul(min(vector_of<G>(b.p),c),D);
        if (sign_of(norm(cross(n,u))) || sign_of(norm(cross(n,v))))
            return T::unsupported;
        G A = D*G(b.lower)-R, C = D*G(b.upper)-R, H = D*G(b.height);
        G W = C-A, B = norm(u), z = dot(v,u);
        int f0 = sign_of(kw(A)+norm(v)-kw(r));
        // z/√B is the signed axial distance from the begin point to the torus center.
        int f1 = sum(B*(kw(C)+norm(v)+kw(H)-kw(r)),G(2)*H*z,B);
        int g0 = sum(B*A*W,H*z,B), g1 = sum(B*(C*W+kw(H)),H*z,B);
        if (g0>=0 || g1<=0) {
            if (f0*f1>0) return T::empty;
            return (!f0 && !g0) || (!f1 && !g1) ? T::tangent_circle : T::circle;
        }
        int disc = sum(B*((kw(H)+kw(W))*kw(r)-kw(A*H))-kw(W*z),G(2)*A*H*W*z,B);
        if (disc<=0) return disc ? T::empty : T::tangent_circle;
        int count = (f0>=0)+(f1>=0);
        return count==2 ? T::two_circles : count ? T::circle : T::empty;
    }

    T determine(const Partner& partner) {
        if (auto t = std::get_if<Torus>(&partner)) return second(*t);
        if (auto k = std::get_if<Cone>(&partner)) return cone(*k);
        const auto& d = std::get<Surface>(partner);
        if (d.kind==algebra::Kind::plane) return face(d);
        V<G> v = mul(min(c,vector_of<G>(d.p)),D);
        if (d.kind==algebra::Kind::sphere) return sphere(v,D*G(d.r));
        if (d.kind==algebra::Kind::cylinder) return cylinder(v,vector_of<G>(d.axis),D*G(d.r));
        return T::unsupported;
    }
};

void validation(const Torus& a) {
    if (a.axis==Vector{} || a.r.sign()<=0 || compare(a.R,a.r)<=0)
        throw std::invalid_argument("a ring torus needs an axis and R > r > 0");
}
} // namespace

Category category(const Torus& a,const Partner& b) {
    if (auto d=std::get_if<Surface>(&b); d && d->kind==algebra::Kind::torus)
        return category(a,Torus{d->p,d->axis,d->R,d->r});
    validation(a);
    if (auto t = std::get_if<Torus>(&b)) validation(*t);
    if (auto k = std::get_if<Cone>(&b)) {
        if (k->axis==Vector{} || k->height<=0 || k->lower<0 || k->upper<0 || (!k->lower && !k->upper))
            throw std::invalid_argument("invalid cone");
    }
    Check<Interval> trial(a);
    auto outcome = trial.determine(b);
    if (trial.decided) return {outcome,true};
    return {Check<BigInt>(a).determine(b),false};
}

const char* name(Type type) {
    switch (type) {
    case T::unknown: return "unknown";
    case T::unsupported: return "unsupported";
    case T::empty: return "empty";
    case T::together: return "together";
    case T::touch_point: return "touch_point";
    case T::touch_points: return "touch_points";
    case T::touch_case: return "touch_case";
    case T::tangent_circle: return "tangent_circle";
    case T::circle: return "circle";
    case T::two_circles: return "two_circles";
    case T::villarceau: return "villarceau";
    case T::node: return "node";
    case T::two_knots: return "two_nodes";
    case T::one_loop: return "one_loop";
    case T::two_loops: return "two_loops";
    case T::general: return "general";
    }
    throw std::invalid_argument("unknown intersection type");
}
} // namespace revolution
