#version 440
layout(location=0) in vec3 pos;
layout(location=1) in vec3 normal;
layout(location=2) in vec4 opt;
layout(location=0) out vec3 n;
layout(location=1) out vec4 flags;
void main(){gl_Position=vec4(pos,1);n=normal;flags=opt;}
