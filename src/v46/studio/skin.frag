#version 440
layout(location=0) in vec3 n;
layout(location=1) in vec4 flags;
layout(location=0) out vec4 frag;
void main(){
 if(flags.y>0.5 && flags.x<0)discard;
 vec3 N=normalize(n);
 float l=0.29+0.66*max(dot(N,normalize(vec3(-.45,.72,1.))),0.)+.16*max(dot(N,normalize(vec3(.9,.2,.3))),0.);
 l+=.07*pow(1.-abs(N.z),3.);
 float visibility=clamp(1.+flags.z,.16,1.);
 l*=visibility;
 vec3 color=mix(vec3(.98,.988,1.)*l,vec3(.13,.19,.22),max(flags.z,0.));
 if(flags.z>.5){
   color=flags.x<.5?vec3(.24,.25,.30):flags.x<1.5?vec3(.05,.53,.68):flags.x<2.5?vec3(.85,.48,.12):vec3(.21,.35,.86);
 }
 frag=vec4(color*flags.w,flags.w);
}
