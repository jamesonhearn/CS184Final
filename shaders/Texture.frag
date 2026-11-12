#version 330

uniform vec3 u_cam_pos;
uniform vec3 u_light_pos;
uniform vec3 u_light_intensity;

uniform sampler2D u_texture_1;

in vec4 v_position;
in vec4 v_normal;
in vec4 v_tangent;
in vec2 v_uv;

out vec4 out_color;

void main() {
	vec4 tex = texture(u_texture_1, v_uv);
	float keep_attribs = 1e-7 * (v_normal.x + v_tangent.x);
	out_color = vec4(clamp(tex.rgb + vec3(keep_attribs), 0.0, 1.0), tex.a);
}
