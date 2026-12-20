import * as THREE from 'three';

/** Adds living surface detail to a physical material: mottling, lobules, fine vessels, relief and a warm rim. */
export function tissue(material: THREE.MeshPhysicalMaterial, opts: { grain: number; vein: number; relief: number }) {
  material.onBeforeCompile = (shader) => {
    shader.uniforms.uGrain = { value: opts.grain };
    shader.uniforms.uVein = { value: opts.vein };
    shader.uniforms.uRelief = { value: opts.relief };
    shader.vertexShader = shader.vertexShader
      .replace('#include <common>', '#include <common>\nvarying vec3 vTissue;')
      .replace('#include <project_vertex>', '#include <project_vertex>\nvTissue = (modelMatrix * vec4(transformed, 1.0)).xyz;');
    shader.fragmentShader = shader.fragmentShader
      .replace('#include <common>', `#include <common>
varying vec3 vTissue;
uniform float uGrain; uniform float uVein; uniform float uRelief;
float th(vec3 p) { p = fract(p * 0.3183099 + 0.1); p *= 17.0; return fract(p.x * p.y * p.z * (p.x + p.y + p.z)); }
float tn(vec3 x) { vec3 i = floor(x); vec3 f = fract(x); f = f * f * (3.0 - 2.0 * f);
  return mix(mix(mix(th(i), th(i + vec3(1,0,0)), f.x), mix(th(i + vec3(0,1,0)), th(i + vec3(1,1,0)), f.x), f.y),
    mix(mix(th(i + vec3(0,0,1)), th(i + vec3(1,0,1)), f.x), mix(th(i + vec3(0,1,1)), th(i + vec3(1,1,1)), f.x), f.y), f.z); }
float tf(vec3 p) { return tn(p) * 0.57 + tn(p * 2.3) * 0.28 + tn(p * 5.1) * 0.15; }
float vessel(vec3 p) { float n = tn(p + tn(p * 2.0) * 0.9); return pow(1.0 - abs(n * 2.0 - 1.0), 18.0); }`)
      .replace('#include <color_fragment>', `#include <color_fragment>
vec3 tp = vTissue * uGrain;
float mottle = tf(tp);
diffuseColor.rgb *= 0.76 + 0.48 * mottle;
float v = max(vessel(vTissue * 3.1), 0.75 * vessel(vTissue * 6.7 + 9.0)) * uVein;
diffuseColor.rgb = mix(diffuseColor.rgb, vec3(0.20, 0.008, 0.016), clamp(v, 0.0, 0.85));
if (!gl_FrontFacing) diffuseColor.rgb = mix(diffuseColor.rgb, vec3(0.55, 0.16, 0.14), 0.45) * (0.55 + 0.9 * tn(vTissue * 9.0));`)
      .replace('#include <normal_fragment_maps>', `#include <normal_fragment_maps>
float height = (tf(vTissue * uGrain * 1.9) + vessel(vTissue * 3.1) * uVein * 0.6) * uRelief * 0.45;
vec3 dpx = dFdx(-vViewPosition); vec3 dpy = dFdy(-vViewPosition);
vec3 r1 = cross(dpy, normal); vec3 r2 = cross(normal, dpx);
float det = dot(dpx, r1);
normal = normalize(abs(det) * normal - sign(det) * (dFdx(height) * r1 + dFdy(height) * r2));`)
      .replace('#include <opaque_fragment>', `float rim = pow(1.0 - clamp(dot(normal, normalize(vViewPosition)), 0.0, 1.0), 3.0);
outgoingLight += vec3(1.0, 0.55, 0.3) * rim * 0.22;
#include <opaque_fragment>`);
  };
  material.customProgramCacheKey = () => 'tissue';
  return material;
}
