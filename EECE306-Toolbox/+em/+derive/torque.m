function T = torque(s1,s2,rc)
%TORQUE Net torque on S2 about RC due to S1, in N m.
%   T=EM.DERIVE.TORQUE(S1,S2,RC) sums (pos-RC) x element force.
%   RC is a 1x3 Cartesian point in m. Both sources must have the same type.
%   See also EM.DERIVE.FORCE.
validateattributes(rc,{'numeric'},{'real','finite','size',[1 3]},mfilename,'rc');
f = em.derive.internal.elementForce(s1,s2);
T = sum(cross(s2.pos-rc,f,2),1);
end
