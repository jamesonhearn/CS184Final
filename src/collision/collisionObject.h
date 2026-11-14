#ifndef COLLISIONOBJECT
#define COLLISIONOBJECT

namespace nanogui { class GLShader; }

#include "../clothMesh.h"

using namespace CGL;
using namespace std;

class CollisionObject {
public:
	virtual ~CollisionObject() {}
  virtual void render(nanogui::GLShader &shader) = 0;
  virtual void collide(PointMass &pm) = 0;

private:
  double friction;
};

#endif /* COLLISIONOBJECT */
