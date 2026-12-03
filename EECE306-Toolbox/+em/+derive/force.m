function F = force(s1,s2)
%FORCE Net force on S2 produced by S1, a 1x3 vector in N.
%   F=EM.DERIVE.FORCE(S1,S2) sums q*w*E for charge pairs or Idl x B for
%   current pairs. Mixed types and coincident source/target elements error.
%   See also EM.DERIVE.TORQUE, EM.FIELD.B.
F = sum(em.derive.internal.elementForce(s1,s2),1);
end
