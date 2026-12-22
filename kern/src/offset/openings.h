#pragma once
// Faces taken out of a hull leave openings, and an opening that lies on one surface closes with a part of that surface.
//
// The chosen faces together have a boundary: the loops that remain when the edges between two chosen faces drop out. Run
// through in the sense of the chosen faces, such a loop has on its left what replaces them. If the free faces along a loop all
// lie on one surface with one outward side, the closing face is the part of that surface to the left of the loop, also where the
// loop crosses the seams between those free faces. That part is bounded, or the opening does not close.
//
// Sources: literatuur/face_editing.md.
#include "blend/rolling_ball.h"
#include "offset/offset.h"
#include <vector>

namespace wkern::noffset {
// Are a and b the same unbounded surface (within tol)? Never for free-form faces.
bool same_carrier(const rolling_ball::Surface& a,const rolling_ball::Surface& b,double tol);
// A lower bound of the distance from q to an unbounded surface, exact but for a cone beyond its apex and zero for a free form.
double distance_from(free11::P q,const rolling_ball::Surface& d);
// The hull with neighbouring faces on one surface joined into one face, and for every old face the number of its new one. Faces
// that would be left without a boundary stay as they are. with (per face, or empty): only join what hangs together with these.
rolling_ball::Hull joined(const rolling_ball::Hull& r,Join join,std::vector<int>& face,const std::vector<char>& with={});
// The hull of these faces, with loops in the numbers of r: only the edges and points they use, in the order of use. Every edge
// has to be there twice, once in each sense; what is the text of the refusal (null: do not ask).
rolling_ball::Hull hull_of(const rolling_ball::Hull& r,std::vector<rolling_ball::Face> faces,const char* what);
// The faces that close the openings the chosen faces leave, with loops in the numbers of r. Refuses with the cause.
std::vector<rolling_ball::Face> closing_faces(const rolling_ball::Hull& r,const std::vector<char>& chosen);
// Refuses unless no free face comes into the closing faces: proven with boxes around the pieces of both.
void require_clear(const rolling_ball::Hull& r,const std::vector<char>& chosen,const std::vector<rolling_ball::Face>& closing);
// The hull without the chosen faces and with the closing ones, which join the faces beside them where the result can still be cut
// into patches; the shape is the same.
rolling_ball::Hull close_openings(const rolling_ball::Hull& r,const std::vector<char>& chosen,const std::vector<rolling_ball::Face>& closing);
}
