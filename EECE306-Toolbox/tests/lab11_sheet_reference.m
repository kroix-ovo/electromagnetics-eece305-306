function L = lab11_sheet_reference(h)
% Independent full-space inductance of a unit-radius continuous winding.
% Integrate the exact equal-radius loop mutual inductance over pair
% separations. The substitution s=h*t^2 resolves the logarithmic endpoint.
[t,w] = em.quad.nodes(0,1,240,'gauss');
s = h*t.^2;
q = s.^2./(4+s.^2);
m = 1-q;
K = zeros(size(q)); E = K;
regular = q>=1e-8;
[K(regular),E(regular)] = ellipke(m(regular));
% Leading complementary-parameter expansion with first correction.
u = log(4./sqrt(q(~regular)));
v = q(~regular);
K(~regular) = u+(v/4).*(u-1);
E(~regular) = 1+(v/2).*(u-.5);
M = em.const.mu0().*((2-m).*K-2*E)./sqrt(m);
L = 2*(20/h)^2 * sum(w.*(h-s).*M.*(2*h*t));
end
