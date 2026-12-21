#version 440
layout(location=0) in vec3 n;
layout(location=0) out vec4 frag;
void main() {
    vec3 N=normalize(n);
    if(N.z < 0.) N=-N;
    float key=max(dot(N,normalize(vec3(-.45,.70,1.))),0.);
    float rim=pow(1.-abs(N.z),2.);
    // The constant blue-red difference permits checking the opacity directly
    // against the unmodified frame, including over dark cage edges.
    vec3 color=vec3(.10,.47,.87)+vec3(.12,.17,.12)*key-vec3(.06,.11,.06)*rim;
    const float alpha=.38;
    frag=vec4(color*alpha,alpha);
}
