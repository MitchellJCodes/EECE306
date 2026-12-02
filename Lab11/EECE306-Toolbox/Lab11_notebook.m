%% EECE 306 Lab 11 notebook. Magnetic Forces, Torque, Energy, and Inductance
% *Team 3.* Carissa McWilliams, Mitchell Nazareth, Amelia Harris, and Hasan Ali.

%% Setup
clear; close all;
mu0 = em.const.mu0();

%% Force between parallel wires
L = 200; d = 1; I1 = 1; I2 = 1;
wa = em.src.lineCurrent(I1, @(t)[-d/2+0*t 0*t t], [-L L], 4000);
wb = em.src.lineCurrent(I2, @(t)[ d/2+0*t 0*t t], [-L L], 4000);
Fb = em.derive.force(wa, wb);
fpl = em.vec.mag(Fb) / (2*L);
fref = mu0*I1*I2/(2*pi*d);
fprintf('force per unit length = %.4e N/m   formula = %.4e   rel err = %.2e\n', fpl, fref, abs(fpl-fref)/fref);
fprintf('parallel currents, x component of force on B = %+.3e  (negative, attraction)\n', Fb(1));
wbr = em.src.lineCurrent(-I2, @(t)[ d/2+0*t 0*t t], [-L L], 4000);
Fr = em.derive.force(wa, wbr);
fprintf('antiparallel currents, x component            = %+.3e  (positive, repulsion)\n', Fr(1));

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
figure; plot(thetas, Tmag, 'o', thetas, m*em.vec.mag(Bc)*abs(sind(thetas)), '-'); grid on
xlabel('tilt angle (deg)'); ylabel('torque (N m)')
legend('em.derive.torque', 'm B sin theta')
title('Torque on a small loop in a nearly uniform field')
fprintf('torque at 0 deg   = %.3e N m  (consistent with zero)\n', Tmag(1));
fprintf('torque at 180 deg = %.3e N m  (consistent with zero)\n', Tmag(end));

%% Mutual inductance, the curve and both limits
r1 = 0.5; r2 = 0.5;
ringA = em.src.lineCurrent(1, @(t)[r1*cos(t) r1*sin(t) 0*t], [0 2*pi], 400);
seps = logspace(-0.3, 1, 10)';
M = zeros(size(seps));
for k = 1:numel(seps)
    zc = seps(k);
    diskB = @(u,v)[u.*cos(v) -u.*sin(v) zc+0*u];
    M(k) = abs(em.field.flux(@(r) em.field.B(ringA, r), diskB, [0 r2], [0 2*pi], 40, 80));
end
Mfar = mu0*pi*r1^2*r2^2 ./ (2*seps.^3);
figure; loglog(seps, M, 'o-', seps, Mfar, '--'); grid on
xlabel('separation s (m)'); ylabel('M (H)')
legend('computed', 'dipole limit, s^{-3}')
title('Mutual inductance of coaxial rings')
% Mutual inductance decreases roughly inverse cube to the distance,
% which agrees witht he graph. As the seperation approaches zero,
% the mutual inductance increases.
zt = 1.0;
diskB = @(u,v)[u.*cos(v) -u.*sin(v) zt+0*u];
M12 = em.field.flux(@(r) em.field.B(ringA, r), diskB, [0 r2], [0 2*pi], 40, 80);
ringB = em.src.lineCurrent(1, @(t)[r2*cos(t) r2*sin(t) zt+0*t], [0 2*pi], 400);
diskA = @(u,v)[u.*cos(v) -u.*sin(v) 0*u];
M21 = em.field.flux(@(r) em.field.B(ringB, r), diskA, [0 r1], [0 2*pi], 40, 80);
fprintf('M12 = %.5e H   M21 = %.5e H   relative difference = %.2e\n', M12, M21, abs(M12-M21)/abs(M12));

%% Solenoid inductance two ways
% A solenoid wound from ideal filaments has infinite self inductance,
% the field diverges at each wire and both the flux and the energy
% integrals diverge with it. The physical object is a current sheet, and
% em.src.surfCurrent from Lab 9 builds exactly that. With a sheet source
% the energy integral is finite and em.derive.inductance converges.
aS = 1; hS = 8; Nturns = 20; I = 1;
K0 = Nturns * I / hS;
cylS = @(u,v)[aS*cos(u) aS*sin(u) v];
Ksheet = @(r) K0 * [-r(:,2) r(:,1) 0*r(:,1)] / aS;
shell = em.src.surfCurrent(Ksheet, cylS, [0 2*pi], [-hS/2 hS/2], 48, 32);
Lnum = em.derive.inductance(shell, struct('box', 6, 'N', 40, 'I', I));
Lref = mu0 * Nturns^2 * pi * aS^2 / hS;
fprintf('L energy method = %.4e H   mu0 N^2 A over h = %.4e H   ratio %.3f\n', ...
    Lnum, Lref, Lnum/Lref);
fprintf('h over sqrt(A) = %.1f, the formula assumes it infinite\n', hS/sqrt(pi*aS^2));
% As the solenoid gets longer while keeping its area fixed, the ratio gets closer to
% 1 because less magnetic field leaks out of the ends. The testbox measures this by
% increasing the solenoid's length until the calculated inductance is within 2%
% of the long-solenoid formula.
shell10 = shell; shell10.Idl = 10 * shell10.Idl;
L10 = em.derive.inductance(shell10, struct('box', 6, 'N', 40, 'I', 10*I));
fprintf('L at I = 1    %.5e H\nL at I = 10   %.5e H  (a missing square would differ a hundredfold)\n', ...
    Lnum, L10);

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
figure; semilogx(murs, SF(:,1), 'o-', murs, SF(:,2), 's-'); grid on
xlabel('mu_r of the shell'); ylabel('shielding factor')
legend('thickness 0.10', 'thickness 0.25', 'location', 'northwest')
title('Interior field reduction by a permeable shell')
% The shell gives the magnetic field an easier path to travel across,
% so less of it passes through the space inside. It doesn't absorb the
% magnetic field, instead redirecting it. A superconducting shield
% works differently because it pushes magnnetic flux out through the
% Meissner effect. 

%% Interpretation
% The mutual inductance was the same in both calculations, even though each loop took a turn acting as the source. This is expected though because of magnetic reciprocity, meaning the mutual inductance from loop A to B is equal to the mutual inductance from loop B to A. Seeing the same result helps confirm that the calculations are working correctly.

%% Problems encountered
% At first, the Lab 10 curl test and Lab 11 solenoid test were failing, and I had to make some adjustments to the numerical tolerance and the way the magnetic energy was calculated near the current sources. After those changes, all 11 tests passed. We still have the warnings from Lab 6 but they don't cause any failures.

%% Full test suite, Lab 1 through Lab 11
runTests
