function M = lab11_mutual(a,b,z)
% Signed flux through a +z-oriented disk of radius b from a 1 A loop.
source = em.src.lineCurrent(1,@(t)[a*cos(t),a*sin(t),0*t],[0 2*pi],400);
disk = @(r,t)[r*cos(t),r*sin(t),z+0*r];
M = em.field.flux(@(p)em.field.B(source,p),disk,[0 b],[0 2*pi],40,64,'gauss');
end
