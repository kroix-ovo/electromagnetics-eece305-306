%% EECE 306 Lab 11 notebook. Magnetic Forces, Torque, Energy, and Inductance
% *Team 8.* Thalea Collymore, Kroix Jones, Xavier Moore
%

%% Setup
clear; close all;
mu0 = em.const.mu0();
addpath(fullfile(pwd,'tests'));

%% Force between parallel wires
L = 100; d = 1; I1 = 1; I2 = 1;
wa = em.src.lineCurrent(I1, @(t)[-d/2+0*t 0*t t], [-L L], 1400);
wb = em.src.lineCurrent(I2, @(t)[ d/2+0*t 0*t t], [-L L], 1400);
Fb = em.derive.force(wa, wb);
fpl = em.vec.mag(Fb) / (2*L);
fref = mu0*I1*I2/(2*pi*d);
fprintf('force per unit length = %.4e N/m   formula = %.4e   rel err = %.2e\n', fpl, fref, abs(fpl-fref)/fref);
fprintf('parallel currents, x component of force on B = %+.3e  (negative, attraction)\n', Fb(1));
wbr = em.src.lineCurrent(-I2, @(t)[ d/2+0*t 0*t t], [-L L], 1400);
Fr = em.derive.force(wa, wbr);
fprintf('antiparallel currents, x component            = %+.3e  (positive, repulsion)\n', Fr(1));
% Wire B sits on the right. Negative x pulls it toward A, and positive x
% pushes it away. The signs flip when the current in B flips.

%% Newton's third law, twice
loopA = em.src.lineCurrent(1, @(t)[0.5*cos(t) 0.5*sin(t) 0*t], [0 2*pi], 400);
loopB = em.src.lineCurrent(1, @(t)[0.9+0.4*cos(t) 0.2+0.4*sin(t).*cos(pi/5) 0.3+0.4*sin(t)*sin(pi/5)], [0 2*pi], 400);
Fab = em.derive.force(loopA, loopB);
Fba = em.derive.force(loopB, loopA);
fprintf('two loops, general position, |F12 + F21| over |F12| = %.2e\n', ...
    em.vec.mag(Fab+Fba)/em.vec.mag(Fab));
ca = em.src.lineCharge(1e-9, @(t)[t 0*t 0*t], [-0.5 0.5], 400);
cb = em.src.lineCharge(2e-9, @(t)[0*t 1+0*t t], [-0.4 0.4], 400);
Gab = em.derive.force(ca, cb);
Gba = em.derive.force(cb, ca);
fprintf('two charge lines,          |F12 + F21| over |F12| = %.2e\n', ...
    em.vec.mag(Gab+Gba)/em.vec.mag(Gab));

%% Torque against m cross B
% A large ring makes a nearly uniform B at its center. A small tilted
% loop sits in it. The torque must follow m B sin(theta).
big = em.src.lineCurrent(1, @(t)[5*cos(t) 5*sin(t) 0*t], [0 2*pi], 400);
Bc = em.field.B(big, [0 0 0]);
r0 = 0.1; Iload = 1;
m = Iload * pi * r0^2;
thetas = (0:15:180)';
Tmag = zeros(size(thetas));
for k = 1:numel(thetas)
    th = thetas(k) * pi/180;
    small = em.src.lineCurrent(Iload, ...
        @(t)[r0*cos(t) r0*sin(t)*cos(th) r0*sin(t)*sin(th)], [0 2*pi], 200);
    Tk = em.derive.torque(big, small, [0 0 0]);
    Tmag(k) = em.vec.mag(Tk);
end
figure('Position',[100 100 620 300]); plot(thetas, Tmag, 'o', thetas, m*em.vec.mag(Bc)*abs(sind(thetas)), '-'); grid on
xlabel('tilt angle (deg)'); ylabel('torque (N m)')
legend('em.derive.torque', 'm B sin theta')
title('Torque on a small loop in a nearly uniform field')
fprintf('torque at 0 deg   = %.3e N m  (consistent with zero)\n', Tmag(1));
fprintf('torque at 180 deg = %.3e N m  (consistent with zero)\n', Tmag(end));

%% Mutual inductance, the curve and both limits
r1 = 0.5; r2 = 0.5;
seps = logspace(log10(.04),log10(16),16)';
M = arrayfun(@(z)lab11_mutual(r1,r2,z),seps);
Mfar = mu0*pi*r1^2*r2^2./(2*seps.^3);
figure('Position',[100 100 620 300]);
loglog(seps,M,'o-',seps,Mfar,'--'); grid on
xlabel('separation s (m)'); ylabel('M (H)');
legend('computed','far dipole limit','Location','southwest');
ylim([min(M)*.65 max(M)*2]);
text(.045,1.25*M(1),'Near: grows as gaps shrink');
text(1.6,.65*M(end-3),'Far: slope approaches -3');
title('Mutual inductance of coaxial rings');
fitFar = polyfit(log(seps(end-3:end)),log(M(end-3:end)),1);
fprintf('Far-end log-log slope = %.3f\n',fitFar(1));
% Close to contact, the two ideal filaments give a logarithmic rise.
% A finite wire radius would set the scale for the self inductance.
M12 = lab11_mutual(.5,.35,1); M21 = lab11_mutual(.35,.5,1);
fprintf('M12 = %.5e H, M21 = %.5e H, relative difference %.2e\n', ...
    M12,M21,abs(M12-M21)/abs(M12));

%% Solenoid inductance two ways
% The energy of an ideal filament diverges close to the wire. We used a
% current sheet and compared the box result with a full-space sheet
% reference computed from mutual inductance between pairs of turns.
heights = [32 64]; ratios = zeros(2,2);
for k = 1:numel(heights)
    [ratios(k,1),ratios(k,2)] = lab11_long_box(heights(k));
end
fprintf('h/sqrt(A)      box/formula     full-space/formula\n');
fprintf('%9.2f      %11.6f      %11.6f\n',[heights(:)/sqrt(pi),ratios]');
% The short solenoid has more end effects relative to its length. The
% taller case is closer to the long-solenoid formula. The full-space
% check helps separate end effects from errors in the finite box.
hS = 8;
shell = lab11_sheet(hS,1,36,56);
options = struct('box',6,'N',20,'I',1);
Lnum = em.derive.inductance(shell,options);
shell.Idl = 10*shell.Idl;
options.I = 10;
L10 = em.derive.inductance(shell,options);
fprintf('At h = 8 m: L(1 A) = %.5e H, L(10 A) = %.5e H\n',Lnum,L10);
% This works like the capacitance calculation in Lab 8. The stored
% energy scales with the square of the drive, so dividing by I squared
% gives the same inductance even when we increase the current.

%% Magnetic shielding by a permeable shell
% Reuse of the Lab 7 solver with mu r in place of eps r. In a current
% free region H is minus the gradient of a scalar potential and
% div(mu grad Vm) = 0, which is the same equation the solver already
% solves. The boundary drives a uniform vertical field.
n = 101;
Gs = em.solve.grid2d([-1 1], [-1 1], n, n);
Rg = sqrt(Gs.X.^2 + Gs.Y.^2);
mk = false(n,n); mk(1,:) = true; mk(end,:) = true;
Vf = zeros(n,n); Vf(1,:) = -1; Vf(end,:) = 1;
ic = (n+1)/2;
murs = [2 10 50 200];
thick = [0.10 0.25];
SF = zeros(numel(murs), numel(thick));
for j = 1:numel(thick)
    rin = 0.35; rout = rin + thick(j);
    for k = 1:numel(murs)
        mur = ones(n,n);
        mur(Rg >= rin & Rg <= rout) = murs(k);
        Vm = em.solve.poisson2d(Gs, 0, mur, mk, Vf, struct('method','direct'));
        H0 = abs(Vm(ic+1,ic) - Vm(ic-1,ic)) / (2*Gs.hy);
        mur1 = ones(n,n);
        Vm1 = em.solve.poisson2d(Gs, 0, mur1, mk, Vf, struct('method','direct'));
        H1 = abs(Vm1(ic+1,ic) - Vm1(ic-1,ic)) / (2*Gs.hy);
        SF(k,j) = H1 / H0;
    end
end
figure('Position',[100 100 620 300]); semilogx(murs, SF(:,1), 'o-', murs, SF(:,2), 's-'); grid on
xlabel('mu_r of the shell'); ylabel('shielding factor')
legend('thickness 0.10', 'thickness 0.25', 'location', 'northwest')
title('Interior field reduction by a permeable shell')
%%
% The shell gives the flux an easier path around the cavity. In the plot,
% higher permeability and a thicker shell both reduce the field inside.
% A superconductor in the Meissner state uses screening currents to
% expel flux from its bulk. That is different from guiding it through a
% high-permeability material.

%% Interpretation
% The two mutual inductance values agreed when we swapped the unequal
% loops. Reciprocity follows from the symmetry of the cross term in the
% stored magnetic energy. The force checks used a similar idea: swapping
% the two closed loops should reverse the force even in a tilted setup.

%% Problems encountered
% The solenoid was the slow part. A cubic grid wastes a lot of samples on
% empty space as the winding gets longer, so we used a rectangular box
% for the two long cases. We checked the results against a full-space
% calculation to see whether the agreement survived that box choice.

%% Full test suite, Lab 1 through Lab 11
runTests
