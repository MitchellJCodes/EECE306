function test_11 = test_lab11()
%TEST_LAB11 Magnetic force, torque, energy, and inductance.
clear; close all;
mu0 = em.const.mu0();

%% 1-2. Parallel-wire force magnitude and direction
Lwire = 200; d = 1; I1 = 1; I2 = 1;
wire1 = em.src.lineCurrent(I1,@(t)[-d/2+0*t,0*t,t],[-Lwire Lwire],4000);
wire2 = em.src.lineCurrent(I2,@(t)[ d/2+0*t,0*t,t],[-Lwire Lwire],4000);
Fparallel = em.derive.force(wire1,wire2);
fpl = em.vec.mag(Fparallel)/(2*Lwire);
fref = mu0*I1*I2/(2*pi*d);
assert(abs(fpl-fref)/fref < 0.02, ...
    sprintf('Parallel-wire force per length %.6g differs from %.6g by >2%%',fpl,fref));
assert(Fparallel(1) < 0, ...
    'Parallel currents should attract: force on wire 2 must point toward wire 1.');

wire2Reverse = em.src.lineCurrent(-I2,@(t)[d/2+0*t,0*t,t],[-Lwire Lwire],4000);
Fantiparallel = em.derive.force(wire1,wire2Reverse);
assert(Fantiparallel(1) > 0, ...
    'Antiparallel currents should repel: force on wire 2 must point away from wire 1.');
fprintf('  Parallel wires: %.5e N/m (reference %.5e); signs %+.3e, %+.3e N\n', ...
    fpl,fref,Fparallel(1),Fantiparallel(1));

%% 3. Newton's third law for two nonsymmetric current loops
loopA = em.src.lineCurrent(1, ...
    @(t)[0.5*cos(t),0.5*sin(t),0*t],[0 2*pi],240,'gauss');
loopB = em.src.lineCurrent(1, ...
    @(t)[0.9+0.4*cos(t), ...
         0.2+0.4*sin(t)*cos(pi/5), ...
         0.3+0.4*sin(t)*sin(pi/5)],[0 2*pi],240,'gauss');
F21 = em.derive.force(loopA,loopB);
F12 = em.derive.force(loopB,loopA);
thirdLawCurrent = em.vec.mag(F21+F12)/max(em.vec.mag(F21),realmin);
assert(thirdLawCurrent < 1e-8, ...
    sprintf('Newton third law failed for current loops: relative residual %.3e',thirdLawCurrent));

%% 4. Newton's third law for two charge distributions
chargeA = em.src.lineCharge(1e-9,@(t)[t,0*t,0*t],[-0.5 0.5],160,'gauss');
chargeB = em.src.lineCharge(2e-9,@(t)[0*t,1+0*t,t],[-0.4 0.4],160,'gauss');
G21 = em.derive.force(chargeA,chargeB);
G12 = em.derive.force(chargeB,chargeA);
thirdLawCharge = em.vec.mag(G21+G12)/max(em.vec.mag(G21),realmin);
assert(thirdLawCharge < 1e-8, ...
    sprintf('Newton third law failed for charge lines: relative residual %.3e',thirdLawCharge));
mixedRejected = false;
try
    em.derive.force(loopA,chargeA);
catch
    mixedRejected = true;
end
assert(mixedRejected,'A mixed charge/current force pair must be rejected.');

%% 5-6. Torque vector against m cross B at five orientations
big = em.src.lineCurrent(1,@(t)[5*cos(t),5*sin(t),0*t],[0 2*pi],400,'gauss');
Bc = em.field.B(big,[0 0 0]);
r0 = 0.1; Iload = 1; area = pi*r0^2; m = Iload*area;
angles = [0 pi/4 pi/2 3*pi/4 pi];
for k = 1:numel(angles)
    th = angles(k);
    small = em.src.lineCurrent(Iload, ...
        @(t)[r0*cos(t),r0*sin(t)*cos(th),r0*sin(t)*sin(th)], ...
        [0 2*pi],240,'gauss');
    T = em.derive.torque(big,small,[0 0 0]);
    moment = [0,-m*sin(th),m*cos(th)];
    Tref = cross(moment,Bc);
    em.test.assertClose(T,Tref,0.015, ...
        sprintf('Torque vector at %.0f degrees',angles(k)*180/pi));
end
Tparallel = em.derive.torque(big, ...
    em.src.lineCurrent(Iload,@(t)[r0*cos(t),r0*sin(t),0*t], ...
    [0 2*pi],240,'gauss'),[0 0 0]);
Tantiparallel = em.derive.torque(big, ...
    em.src.lineCurrent(Iload,@(t)[r0*cos(t),-r0*sin(t),0*t], ...
    [0 2*pi],240,'gauss'),[0 0 0]);
assert(em.vec.mag(Tparallel) < 1e-8 && em.vec.mag(Tantiparallel) < 1e-8, ...
    'Torque must vanish for parallel and antiparallel loop normals.');

%% 7. Long-solenoid inductance approaches mu0*N^2*A/h
% A high aspect ratio makes the finite-solenoid result approach the long
% solenoid expression. The nonuniform integration grid resolves the
% near-field region while extending beyond both ends.
a = 1; h = 60; Nturns = 20; I = 1;
K0 = Nturns*I/h;
cylinder = @(u,v)[a*cos(u),a*sin(u),v];
Ksheet = @(r) K0*[-r(:,2),r(:,1),zeros(size(r,1),1)]/a;
solenoid = em.src.surfCurrent(Ksheet,cylinder,[0 2*pi], ...
    [-h/2 h/2],32,48,'gauss');
Lsol = em.derive.inductance(solenoid, ...
    struct('box',[6 6 36],'N',[40 40 80],'I',I));
Lref = mu0*Nturns^2*pi*a^2/h;
solenoidRatio = Lsol/Lref;
assert(abs(solenoidRatio-1) < 0.02, ...
    sprintf('Long-solenoid inductance ratio %.5f is not within 2%% (h/sqrt(A)=%.2f)', ...
    solenoidRatio,h/sqrt(pi*a^2)));
fprintf('  Solenoid L %.5e H; long-limit %.5e H; ratio %.5f; h/sqrt(A)=%.2f\n', ...
    Lsol,Lref,solenoidRatio,h/sqrt(pi*a^2));

%% 8. Inductance is independent of the excitation current
smallLoop = em.src.lineCurrent(1,@(t)[0.5*cos(t),0.5*sin(t),0*t], ...
    [0 2*pi],96,'gauss');
L1 = em.derive.inductance(smallLoop,struct('box',2,'N',22,'I',1));
smallLoop10 = smallLoop;
smallLoop10.Idl = 10*smallLoop10.Idl;
L10 = em.derive.inductance(smallLoop10,struct('box',2,'N',22,'I',10));
assert(abs(L10-L1)/abs(L1) < 1e-10, ...
    sprintf('Inductance changed with current: L1 %.6g, L10 %.6g',L1,L10));

%% 9-10. Mutual inductance symmetry and inverse-cube far-field limit
r1 = 0.5; r2 = 0.5; separation = 1;
ring1 = em.src.lineCurrent(1, ...
    @(t)[r1*cos(t),r1*sin(t),0*t],[0 2*pi],400,'gauss');
ring2 = em.src.lineCurrent(1, ...
    @(t)[r2*cos(t),r2*sin(t),separation+0*t],[0 2*pi],400,'gauss');
disk2 = @(u,v)[u.*cos(v),-u.*sin(v),separation+0*u];
disk1 = @(u,v)[u.*cos(v),-u.*sin(v),0*u];
M12 = em.field.flux(@(r)em.field.B(ring1,r),disk2,[0 r2],[0 2*pi],40,80);
M21 = em.field.flux(@(r)em.field.B(ring2,r),disk1,[0 r1],[0 2*pi],40,80);
assert(abs(M12-M21)/max(abs(M12),realmin) < 0.01, ...
    sprintf('Mutual inductance is not symmetric: M12 %.6e, M21 %.6e',M12,M21));

farSeparations = [8 12 18];
Mfar = zeros(size(farSeparations));
for k = 1:numel(farSeparations)
    s = farSeparations(k);
    disk = @(u,v)[u.*cos(v),-u.*sin(v),s+0*u];
    Mfar(k) = abs(em.field.flux(@(r)em.field.B(ring1,r), ...
        disk,[0 r2],[0 2*pi],32,64));
end
scaledFar = Mfar.*farSeparations.^3;
assert(abs(scaledFar(end)-scaledFar(end-1))/scaledFar(end) < 0.12, ...
    'Mutual inductance does not approach the expected s^{-3} far-field scaling.');
fprintf('  Mutual inductance: M12 %.5e H, M21 %.5e H; M*s^3 = ',M12,M21);
fprintf('%.5e ',scaledFar);
fprintf('\n');

%% 11. Magnetic energy helper on a uniform field
G = em.solve.grid2d([-1 1],[-1 1],5,7);
B0 = 2.5; mur = 2;
A = B0*ones(size(G.X));
W = em.derive.energyH(G,A,mur);
Wref = 4*B0^2/(2*mu0*mur);
em.test.assertClose(W,Wref,1e-12,'Uniform-field magnetic energy');

disp('  test_lab11 checks complete');
test_11 = true;
end
