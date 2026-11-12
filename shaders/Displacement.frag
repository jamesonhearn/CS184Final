#version 330

uniform vec3 u_cam_pos;
uniform vec3 u_light_pos;
uniform vec3 u_light_intensity;

uniform vec4 u_color;

uniform sampler2D u_texture_2;
uniform vec2 u_texture_2_size;

uniform float u_normal_scaling;
uniform float u_height_scaling;

in vec4 v_position;
in vec4 v_normal;
in vec4 v_tangent;
in vec2 v_uv;

out vec4 out_color;

float h(vec2 uv) {
  // You may want to use this helper function...
	return texture(u_texture_2, uv).r;
}

void main() {
	vec2 du = vec2(1.0 / u_texture_2_size.x, 0.0);
  vec2 dv = vec2(0.0, 1.0 / u_texture_2_size.y);

  float dU = (h(v_uv + du) - h(v_uv)) * u_height_scaling * u_normal_scaling;
  float dV = (h(v_uv + dv) - h(v_uv)) * u_height_scaling * u_normal_scaling;

  vec3 n = normalize(v_normal.xyz);
  vec3 t = normalize(v_tangent.xyz);
  vec3 b = normalize(cross(n, t));
  mat3 TBN = mat3(t, b, n);

  vec3 n_object = normalize(vec3(-dU, -dV, 1.0));
  vec3 n_displaced = normalize(TBN * n_object);

  vec3 l_vec = u_light_pos - v_position.xyz;
  float r2 = max(dot(l_vec, l_vec), 1e-6);
  vec3 l = normalize(l_vec);
  vec3 v = normalize(u_cam_pos - v_position.xyz);
  vec3 h_vec = normalize(l + v);

  vec3 ka = 0.1 * u_color.rgb;
  vec3 kd = 0.8 * u_color.rgb;
  vec3 ks = vec3(0.4);
  vec3 Ia = vec3(1.0);
  float p = 32.0;

  float n_dot_l = max(dot(n_displaced, l), 0.0);
  float n_dot_h = max(dot(n_displaced, h_vec), 0.0);
  vec3 attenuated = u_light_intensity / r2;

  vec3 ambient = ka * Ia;
  vec3 diffuse = kd * attenuated * n_dot_l;
  vec3 specular = ks * attenuated * pow(n_dot_h, p);

  out_color = vec4(ambient + diffuse + specular, 1.0);
}

