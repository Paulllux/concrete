#pragma once
#include "blend/rolling_ball.h"
#include <optional>
#include <vector>

// Offset, shell and draft of a 2.5D hull (route "rond").
//
//   ["offset", d]                                               grow (d > 0) or shrink (d < 0)
//   ["schil", {"soort": "vlakken", "punten": [p, ...]}, t]      hollow out, wall thickness t, open faces
//   ["lossing", {"soort": "vlakken", "punten": [p, ...]}, pull direction, neutral point, degrees]
//
// A 2.5D solid has an axis a: every face is a plane perpendicular to a (a "cap") or a wall parallel to a (plane
// or cylinder about an axis parallel to a). It is then a stack of layers [z_i, z_i+1] x R_i with R_i a planar
// region of line segments and circular arcs.
//
// Offset: the section at height z of the solid grown by d is the union over the layers of R_i grown by s_i(z) =
// sqrt(d^2 - delta_i(z)^2), delta_i the distance from z to the layer. Shrinking is growing the complement. A
// planar offset of a region: every line segment shifted parallel, every arc to radius r +- s, every convex
// corner an arc of radius s; all candidates cut against each other and trimmed globally on distance per piece
// (a test point on either side). In space: a wall becomes a wall (plane, cylinder), a convex edge a cylinder or
// torus, a convex corner a sphere. Between critical heights (layer bounds, caps z_i +- d and events where a
// piece of the section vanishes) the structure of the section stays the same: every piece sweeps a face, every
// vertex an intersection line. Caps come from the symmetric difference of the sections just below and just
// above a critical height.
//
// Shell: the solid minus its cavity; the cavity is the solid extended over the open caps and then shrunk by t.
// Draft: every chosen wall shifts parallel per height, s(z) = -(z - z0) tan a (a plane becomes a slanted plane,
// a cylinder a cone), the vertices cut again with the neighbors.
namespace wkern::noffset {
rolling_ball::Hull offset(const rolling_ball::Hull&,double distance);
// x minus b grown by t, where the grown b meets the boundary of x only inside one planar face of x and b is a 2.5D body along
// the normal of that face: a pocket in it, composed without an intersection. No value where that does not hold.
std::optional<rolling_ball::Hull> subtract_grown(const rolling_ball::Hull& x,const rolling_ball::Hull& b,double t);
// Growing a convex solid (every edge convex or tangent): faces parallel, convex edges become tubes, vertices
// sphere pieces (offset/offset_convex.cpp). offset() takes this route when the solid is not 2.5D.
rolling_ball::Hull convex_offset(const rolling_ball::Hull&,double distance);
// Growing a solid that is neither convex nor 2.5D (offset/offset_general.cpp): the union of the solid with the
// normal sweeps of its faces, the tubes around the sharp convex edges and the spheres in the corners, exact.
rolling_ball::Hull general_offset(const rolling_ball::Hull&,double distance);
// Shell of a solid that is not 2.5D: the solid minus its cavity, the cavity being the solid extended over the
// open planar faces (the prism over each open face, 2t outward) and then shrunk by t (general_offset).
rolling_ball::Hull general_shell(const rolling_ball::Hull&,const std::vector<free11::P>& open,double thickness);
rolling_ball::Hull shell(const rolling_ball::Hull&,const std::vector<free11::P>& open,double thickness);
rolling_ball::Hull draft(const rolling_ball::Hull&,const std::vector<free11::P>& faces,free11::P pull,
                     free11::P neutral,double degrees);
// Direct face operations on a 2.5D solid (the API's FaceOffset and DeleteFace):
// translate_faces: chosen walls parallel by d outward (a plane stays a plane, a cylinder gets radius r +- d),
//   the neighbors cut again; chosen caps shift along the axis (the walls follow);
// remove_faces: chosen walls removed, the neighbors extended until they cut each other (a hole closes).
rolling_ball::Hull translate_faces(const rolling_ball::Hull&,const std::vector<free11::P>& faces,double distance);
rolling_ball::Hull remove_faces(const rolling_ball::Hull&,const std::vector<free11::P>& faces);
// The faces through the points, completed with neighbors on the same surface (plane or cylinder): per face 1 =
// chosen.
std::vector<char> choose_faces(const rolling_ball::Hull&,const std::vector<free11::P>& points,const char* what);
// Face removal on a general hull (offset/delete_face.cpp): every edge between a chosen and a free face lies in
// a loop of the free face that consists only of such edges (a hole or the foot of a protrusion); that loop
// drops out and the free face continues over its own surface. If neighbors have to be extended and cut again,
// remove_faces (2.5D). Otherwise a refusal with the reason.
rolling_ball::Hull remove_general(const rolling_ball::Hull&,const std::vector<free11::P>& faces);
}
