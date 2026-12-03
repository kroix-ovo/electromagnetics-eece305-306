% Force, torque, energy, inductance and reciprocity.
mu11 = em.const.mu0();
wire11 = @(I,x) em.src.lineCurrent(I,@(t)[x+0*t,0*t,t],[-100 100],1400);
wa11 = wire11(1,-.5); wb11 = wire11(1,.5);
f11 = em.derive.force(wa11,wb11);
g11 = em.derive.force(wa11,wire11(-1,.5));
ref11 = mu11/(2*pi)*200;
assert(norm(f11-[-ref11 0 0])<.02*ref11 && f11(1)<0 && g11(1)>0);
assert(norm(f11+g11)<1e-12*ref11);
la11 = em.src.lineCurrent(1,@(t)[.5*cos(t),.5*sin(t),0*t],[0 2*pi],240);
lb11 = em.src.lineCurrent(1,@(t)[.9+.4*cos(t),.2+.4*sin(t)*cos(pi/5),.3+.4*sin(t)*sin(pi/5)],[0 2*pi],240);
qa11 = em.src.lineCharge(1e-9,@(t)[t,0*t,0*t],[-.5 .5],100);
qb11 = em.src.lineCharge(2e-9,@(t)[0*t,1+0*t,t],[-.4 .4],100);
for pair11 = { {la11,lb11}, {qa11,qb11} }
    a11 = pair11{1}{1}; b11 = pair11{1}{2};
    fa11 = em.derive.force(a11,b11);
    fb11 = em.derive.force(b11,a11);
    assert(norm(fa11)>1e-12 && norm(fa11+fb11)<1e-8*norm(fa11));
    shift11 = [.1 .2 -.3];
    assert(norm(em.derive.torque(a11,b11,shift11)-em.derive.torque(a11,b11,[0 0 0])+cross(shift11,fa11))<1e-10*norm(fa11));
end
try
    em.derive.force(qa11,la11);
    error('test_lab11:UnexpectedSuccess','Mixed sources must fail.');
catch err11
    assert(strcmp(err11.identifier,'em:derive:MixedSources'));
end
big11 = em.src.lineCurrent(1,@(t)[5*cos(t),5*sin(t),0*t],[0 2*pi],240);
B11 = em.field.B(big11,[0 0 0]);
for theta11 = linspace(0,pi,5)
    small11 = em.src.lineCurrent(1,@(t)[.1*cos(t),.1*sin(t)*cos(theta11),.1*sin(t)*sin(theta11)],[0 2*pi],120);
    tref11 = cross(pi*.1^2*[0 -sin(theta11) cos(theta11)],B11);
    t11 = em.derive.torque(big11,small11,[0 0 0]);
    assert(norm(t11-tref11)<.002*pi*.1^2*norm(B11));
    if theta11==0 || theta11==pi, assert(norm(t11)<1e-15); end
end
grid11 = em.solve.grid2d([0 2],[0 3],8,7);
mur11 = 2+grid11.X;
assert(abs(em.derive.energyH(grid11,3*sqrt(mur11),mur11)/(27/mu11)-1)<1e-12);
Mab11 = lab11_mutual(.5,.35,1);
Mba11 = lab11_mutual(.35,.5,1);
assert(Mab11>0 && abs(Mab11-Mba11)<1e-8*Mab11);
z11 = [6 12 24];
M11 = arrayfun(@(z)lab11_mutual(.5,.5,z),z11);
p11 = polyfit(log(z11),log(M11),1);
assert(abs(p11(1)+3)<.02);
sheet11 = lab11_sheet(8,1,36,56);
opts11 = struct('box',6,'N',20,'I',1);
L11 = em.derive.inductance(sheet11,opts11);
sheet11.Idl = sheet11.Idl*10;
opts11.I = 10;
assert(L11>0 && abs(em.derive.inductance(sheet11,opts11)/L11-1)<1e-12);
[boxRatio11,refRatio11] = lab11_long_box(64);
assert(abs(boxRatio11-1)<.02,'Box-energy result at h/a=64');
assert(abs(refRatio11-1)<.02 && abs(boxRatio11-refRatio11)<.01, ...
    'Compare box energy with independent full-space sheet result');
fprintf('  Lab 11: parallel force error %.3g, mutual slope %.4f\n',abs(norm(f11)/ref11-1),p11(1));
fprintf('  L/Lref at h/sqrt(A)=%.2f: box %.6f, full-space %.6f\n', ...
    64/sqrt(pi),boxRatio11,refRatio11);
