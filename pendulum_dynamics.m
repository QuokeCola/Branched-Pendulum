clear; clc; close all;

syms t real
syms q1 q2 q3 q4 real
syms dq1 dq2 dq3 dq4 real
syms m1 m2 m3 m4 m5 g real
syms b1 b2 b3 b4 real
syms q1t(t) q2t(t) q3t(t) q4t(t)
syms ddq1 ddq2 ddq3 ddq4 real

r1 = [ 1.0 ;  0.0 ];
r2 = [-2.0 ;  0.0 ];
r3 = [ 0.0 ;  1.0 ];
r4 = [ 0.0 ; -1.0 ];
r5 = [-1.0 ;  0.5 ];
r6 = [ 0.6 ; -1.0 ];
r7 = [-0.6 ; -0.1 ];
r8 = [ 0.6 ; -0.1 ];

q  = [q1; q2; q3; q4];
dq = [dq1; dq2; dq3; dq4];


p1 = rot(q1)*r1;
p2 = rot(q1)*( r2 + rot(q2)*r3 );
p3 = rot(q1)*( r2 + rot(q2)*( r4 + rot(q3)*r5 ) );
p4 = rot(q1)*( r2 + rot(q2)*( r4 + rot(q3)*( r6 + rot(q4)*r7 ) ) );
p5 = rot(q1)*( r2 + rot(q2)*( r4 + rot(q3)*( r6 + rot(q4)*r8 ) ) );

P = {p1, p2, p3, p4, p5};
m = {m1, m2, m3, m4, m5};

T = 0;
V = 0;

for i = 1:5
    vi = jacobian(P{i}, q)*dq;
    T  = T + m{i}*(vi'*vi)/2;
    V  = V + m{i}*g*P{i}(2); 
end
T = simplify(T);
V = simplify(V);
L = T - V;

qt  = [q1t; q2t; q3t; q4t];
dqt = diff(qt, t);

dLddq = jacobian(L,dq).';
dLdq  = jacobian(L,q).';

dLddq_fun = subs(dLddq, [q.' dq.'], [qt.' dqt.']);
ddLddqdt  = diff(dLddq_fun,t);

ddq = [ddq1; ddq2; ddq3; ddq4];
ddLddqdt  = subs(ddLddqdt,[diff(dqt,t).' dqt.' qt.'],[ddq.' dq.' q.']);

EL = simplify(ddLddqdt - dLdq);
% Decouple
M  = simplify(jacobian(EL,ddq));
G  = simplify(subs(EL,[dq; ddq], zeros(size([dq;ddq]))));
Cqd= simplify(EL-M*ddq-G);

m = [m1;m2;m3;m4;m5];

M  = matlabFunction(M  ,Vars={q, m});
Cqd= matlabFunction(Cqd,Vars={q, dq, m});
G  = matlabFunction(G  ,Vars={q, m, g});

m5 = 1;
m4 = m5*abs(r8(1))/abs(r7(1));
m3 = abs(m4*(r6(1)+r7(1))+m5*(r6(1)+r8(1)))/abs(r5(1));
m2 = 1;
m1 = abs(m2*(r2(1)+r3(1))+m3*(r2(1)+r4(1)+r5(1))+m4*(r2(1)+r4(1)+r6(1)+r7(1))+m5*(r2(1)+r4(1)+r6(1)+r8(1)))/abs(r1(1));
m  = [m1; m2; m3; m4; m5];
g  = 9.81;
B   = diag([1 1 1 1]);
% Convert to form ddq = (-C(x,dx)-kx-B dx)/M(x); we need to create a
% expanded state: [x;dx]

odefun = @(tt,x) ([x(5:8);...
                  M(x(1:4),m)\(-Cqd(x(1:4),x(5:8),m)-B*x(5:8)-G(x(1:4),m,g))]);

x0 = [0.2; -0.1; 0.15; -0.2; 0;0;0;0];
[tt, X] = ode45(odefun, [0 20], x0);

%% ---- Live animation ----
% Rebuild world points from the rotation chain at each frame.
Rn = @(a)[cos(a) -sin(a); sin(a) cos(a)];

% resample to even time steps for smooth playback
tg = linspace(tt(1), tt(end), 600);
Qg = interp1(tt, X(:,1:4), tg);

figure('Color','w'); ax = axes; hold(ax,'on'); axis(ax,'equal');
grid(ax,'on'); xlabel('x'); ylabel('y');
xlim([-5 3]); ylim([-5 3]);
title('Branched pendulum');

% graphics handles (created once, updated each frame)
hTrunk = plot(ax,nan,nan,'b-','LineWidth',2);   % q1/q2 trunk + upper branch
hBranch= plot(ax,nan,nan,'r-','LineWidth',2);   % r5 / r6 limbs
hFork  = plot(ax,nan,nan,'-','Color',[0.9 0.7 0],'LineWidth',2); % r7/r8 fork
hMass  = plot(ax,nan,nan,'ko','MarkerFaceColor','k','MarkerSize',8);
hPivot = plot(ax,0,0,'ks','MarkerFaceColor','k');

for k = 1:numel(tg)
    a1=Qg(k,1); a2=Qg(k,2); a3=Qg(k,3); a4=Qg(k,4);

    O   = [0;0];                         % ground pivot
    A   = Rn(a1)*r2;                      % main joint (top of trunk branch)
    M1  = Rn(a1)*r1;                      % mass 1
    M2  = Rn(a1)*( r2 + Rn(a2)*r3 );      % mass 2 (upper branch tip)
    B   = Rn(a1)*( r2 + Rn(a2)*r4 );      % m3 joint
    M3  = Rn(a1)*( r2 + Rn(a2)*( r4 + Rn(a3)*r5 ) );           % mass 3
    C   = Rn(a1)*( r2 + Rn(a2)*( r4 + Rn(a3)*r6 ) );           % lower fork joint
    M4  = Rn(a1)*( r2 + Rn(a2)*( r4 + Rn(a3)*( r6 + Rn(a4)*r7 ) ) ); % mass 4
    M5  = Rn(a1)*( r2 + Rn(a2)*( r4 + Rn(a3)*( r6 + Rn(a4)*r8 ) ) ); % mass 5

    % trunk: pivot->A->B  and the m1 arm (O->M1) and upper branch (A->M2)
    set(hTrunk,'XData',[M1(1) O(1) A(1) B(1)  A(1) M2(1)], ...
               'YData',[M1(2) O(2) A(2) B(2)  A(2) M2(2)]);
    % red limbs from B: B->M3 and B->C
    set(hBranch,'XData',[M3(1) B(1) C(1)],'YData',[M3(2) B(2) C(2)]);
    % yellow fork from C: M4<-C->M5
    set(hFork,'XData',[M4(1) C(1) M5(1)],'YData',[M4(2) C(2) M5(2)]);
    % mass markers
    set(hMass,'XData',[M1(1) M2(1) M3(1) M4(1) M5(1)], ...
              'YData',[M1(2) M2(2) M3(2) M4(2) M5(2)]);

    drawnow limitrate;
    pause(0.005);   % playback speed; remove for max speed
end

function m = rot(a) 
    m = [cos(a) -sin(a); sin(a) cos(a)];
end
