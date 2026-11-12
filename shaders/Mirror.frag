#version 330


uniform vec3 u_cam_pos;

uniform samplerCube u_texture_cubemap;

in vec4 v_position;
in vec4 v_normal;
in vec4 v_tangent;
in vec2 v_uv;

out vec4 out_color;

void main() {
	vec3 n = normalize(v_normal.xyz);
  vec3 wo = normalize(u_cam_pos - v_position.xyz);
	vec3 wi = normalize(reflect(-wo, n) + 1e-6 * (v_uv.x - 0.5) * v_tangent.xyz);
  out_color = texture(u_texture_cubemap, wi);
}
