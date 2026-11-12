#version 330

uniform vec4 u_color;
uniform vec3 u_cam_pos;
uniform vec3 u_light_pos;
uniform vec3 u_light_intensity;

in vec4 v_position;
in vec4 v_normal;
in vec2 v_uv;

out vec4 out_color;

void main() {
	vec3 n = normalize(v_normal.xyz);
  vec3 l_vec = u_light_pos - v_position.xyz;
  float r2 = max(dot(l_vec, l_vec), 1e-6);
  vec3 l = normalize(l_vec);
  vec3 v = normalize(u_cam_pos - v_position.xyz);
  vec3 h = normalize(l + v);

  vec3 ka = 0.1 * u_color.rgb;
  vec3 kd = 0.8 * u_color.rgb;
  vec3 ks = vec3(0.4);
  vec3 Ia = vec3(1.0);
  float p = 32.0;

  float n_dot_l = max(dot(n, l), 0.0);
  float n_dot_h = max(dot(n, h), 0.0);
  vec3 attenuated = u_light_intensity / r2;

  vec3 ambient = ka * Ia;
  vec3 diffuse = kd * attenuated * n_dot_l;
  vec3 specular = ks * attenuated * pow(n_dot_h, p);

  out_color = vec4(ambient + diffuse + specular, 1.0);
}

