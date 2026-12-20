clear; clc; close all;
pkg load symbolic
pkg load control

syms t real
%=========================================
% Обобщённые координаты  
syms x(t) y(t) psi(t) theta(t) theta_L(t) theta_R(t)
q = [x; y; psi; theta; theta_L; theta_R];

syms m_p m_w l d R_w I_x I_y I_z J_w g real
% m_p, m_w : массы платформы и одного колеса
% l: расстояние от оси колёс до ЦМ платформы
% d: расстояние между колёсами
% R_w: радиус колеса
% I_x, I_y, I_z: моменты инерции платформы (в собственной СК)
% J_w: момент инерции колеса относительно его оси

% Матрицы поворота
Ry = [cos(theta), sym(0), sin(theta);
      sym(0), sym(1), sym(0);
      -sin(theta), sym(0), cos(theta)];

Rz = [cos(psi), -sin(psi), sym(0);
      sin(psi),  cos(psi), sym(0);
      sym(0), sym(0), sym(1)];

R = Rz * Ry;   % полная ориентация

% Ось колёс находится на высоте R_w
r_0  = [x; y; R_w];

% ЦМ платформы: смещение на l вдоль «верха» корпуса
r_p  = r_0 + R * [sym(0); sym(0); l];
r_wL = r_0 + R * [sym(0);  d/sym(2); sym(0)];
r_wR = r_0 + R * [sym(0); -d/sym(2); sym(0)];

% Скорости
v_p  = diff(r_p,  t);
v_wL = diff(r_wL, t);
v_wR = diff(r_wR, t);

%Вывод геометрии
disp('r_p  ='); disp(simplify(r_p).');
disp('r_wL ='); disp(simplify(r_wL).');
disp('r_wR ='); disp(simplify(r_wR).');

%===================================
q_dot = diff(q, t);

% Вектор связей
C1 = -sin(psi)*diff(x,t) + cos(psi)*diff(y,t);
C2 =  cos(psi)*diff(x,t) + sin(psi)*diff(y,t) ...
      - (d/2)*diff(psi,t) - R_w*diff(theta_L,t);
C3 =  cos(psi)*diff(x,t) + sin(psi)*diff(y,t) ...
      + (d/2)*diff(psi,t) - R_w*diff(theta_R,t);

% Матрица A (как система эволюционирует сама)
A = [ -sin(psi),  cos(psi),   0,    0,    0,     0;
       cos(psi),  sin(psi), -d/2,   0,  -R_w,   0;
       cos(psi),  sin(psi),  d/2,   0,    0,  -R_w ];

% Проверка: A*q_dot должно совпадать с [C1; C2; C3]
residual = simplify(A * q_dot - [C1; C2; C3]);
%disp('Residual (должен быть [0;0;0]):');
%disp();

%% ========================

% Скалярные символы вместо функциональных (долго искал решение этой проблемы)
syms x_s y_s psi_s theta_s real
syms xd_s yd_s psid_s thetad_s real

% Положения
rp_x = x_s + l*sin(theta_s)*cos(psi_s);
rp_y = y_s + l*sin(theta_s)*sin(psi_s);
rp_z = R_w + l*cos(theta_s);

rwL_x = x_s - (d/2)*sin(psi_s);
rwL_y = y_s + (d/2)*cos(psi_s);

rwR_x = x_s + (d/2)*sin(psi_s);
rwR_y = y_s - (d/2)*cos(psi_s);

% Скорости (прямое дифференцирование по времени (цепное правило))
vp_x = xd_s + l*cos(theta_s)*cos(psi_s)*thetad_s - l*sin(theta_s)*sin(psi_s)*psid_s;
vp_y = yd_s + l*cos(theta_s)*sin(psi_s)*thetad_s + l*sin(theta_s)*cos(psi_s)*psid_s;
vp_z = -l*sin(theta_s)*thetad_s;

vwL_x = xd_s - (d/2)*cos(psi_s)*psid_s;
vwL_y = yd_s - (d/2)*sin(psi_s)*psid_s;

vwR_x = xd_s + (d/2)*cos(psi_s)*psid_s;
vwR_y = yd_s + (d/2)*sin(psi_s)*psid_s;

% Угловая скорость платформы (phi = 0)
om_x = -psid_s*sin(theta_s);
om_y =  thetad_s;
om_z =  psid_s*cos(theta_s);

% Угловые скорости колёс через условия качения
v_long     = cos(psi_s)*xd_s + sin(psi_s)*yd_s;
thetaL_dot = (v_long - (d/2)*psid_s) / R_w;
thetaR_dot = (v_long + (d/2)*psid_s) / R_w;

% Кинетическая энергия
T_p_trans = (1/2)*m_p*(vp_x^2 + vp_y^2 + vp_z^2);
T_p_rot   = (1/2)*(I_x*om_x^2 + I_y*om_y^2 + I_z*om_z^2);
T_w_trans = (1/2)*m_w*(vwL_x^2 + vwL_y^2 + vwR_x^2 + vwR_y^2);
T_w_rot   = (1/2)*J_w*(thetaL_dot^2 + thetaR_dot^2);

T = T_p_trans + T_p_rot + T_w_trans + T_w_rot;

%  Потенциальная энергия
V = m_p * g * (R_w + l*cos(theta_s));

% Лагранжиан
L = T - V;
disp('L собран.');

% ============ Уравнения Лагранжа–д’Аламбера ============

syms xdd_s ydd_s psidd_s thetadd_s real
syms tau_L tau_R real

q_s   = [x_s; y_s; psi_s; theta_s];
qd_s  = [xd_s; yd_s; psid_s; thetad_s];
qdd_s = [xdd_s; ydd_s; psidd_s; thetadd_s];

% Оператор Эйлера–Лагранжа
E = sym(zeros(4,1));
for i = 1:4
    dL_dqdi = diff(L, qd_s(i));
    ddt = sym(0);
    for j = 1:4
        ddt = ddt + diff(dL_dqdi, q_s(j))*qd_s(j) ...
                  + diff(dL_dqdi, qd_s(j))*qdd_s(j);
    end
    E(i) = ddt - diff(L, q_s(i));
end
disp('E-L оператор посчитан.');

% Извлечение M(q) и CG = C + G
M_sym = sym(zeros(4,4));
for i = 1:4
    for j = 1:4
        M_sym(i,j) = simplify( diff(E(i), qdd_s(j)) );
    end
end
CG = simplify( E - M_sym*qdd_s );

%проверка
%disp('M_sym =');
%disp(M_sym);
%disp('CG (должен зависеть только от theta, xd, yd, psid, thetad) =');
%disp(CG);

%% Матрица оставшейся связи (боковая)
A_con = [-sin(psi_s), cos(psi_s), sym(0), sym(0)];

% Базис ядра A_con: S(q): 4x3
S = [ cos(psi_s), sym(0), sym(0);
      sin(psi_s), sym(0), sym(0);
      sym(0),     sym(1), sym(0);
      sym(0),     sym(0), sym(1) ];

% Обобщённые силы от моментов
Q_free = [ (tau_L + tau_R)*cos(psi_s)/R_w;
           (tau_L + tau_R)*sin(psi_s)/R_w;
           (tau_R - tau_L)*d/(2*R_w);
          -(tau_L + tau_R) ];

% Редуцированные уравнения: S' M S v̇ + S' M Ṡ v + S' CG = S' Q ---

% Псевдоскорости
syms v_dot psi_dd theta_dd real
syms v psi_d theta_d real

% Ṡ (только psi_d ненулевой)
S_dot = [ -sin(psi_s)*psi_d, sym(0), sym(0);
           cos(psi_s)*psi_d, sym(0), sym(0);
           sym(0), sym(0), sym(0);
           sym(0), sym(0), sym(0) ];

M_red = simplify( S.' * M_sym * S ); % Матрица энерции
C_red = simplify( S.' * M_sym * S_dot ); % Матрица кориолисовых членов
H_red = simplify( S.' * CG ); % Матрица гравитации
Q_red = simplify( S.' * Q_free ); % Матрица перевода

%% ================
%линеаризация
p_sym = [m_p,  m_w,  l,    d,    R_w,  I_x,  I_y,  I_z,  J_w,  g];
p_val = [10,   0.5,  0.5,  0.4,  0.1,  0.1,  0.1,  0.1,  0.02, 9.81];

M_sym_num = simplify( subs(M_red, p_sym, p_val) );
H_sym_num = simplify( subs(H_red, p_sym, p_val) );   % ещё зависит от theta_s и скоростей
Q_sym_num = simplify( subs(Q_red, p_sym, p_val) );

% M0 при theta_s = 0 
M0 = double( subs(M_sym_num, theta_s, 0) );
disp('M0 ='); disp(M0);

% B_Q: только tau_L, tau_R остаются символами
B_Q = double( subs( [diff(Q_sym_num, tau_L), diff(Q_sym_num, tau_R)], ...
                    [tau_L, tau_R], [0, 0]) );
disp('B_Q (3x2) ='); disp(B_Q);

% Гравитационный член: При нулевых скоростях
H_grav = simplify( subs(H_sym_num, ...
    [psi_s, xd_s, yd_s, psid_s, thetad_s], ...
    [0,     0,    0,    0,      0]) );
disp('H_red при нулевых скоростях (ожидается [0;0;-m_p*g*l*sin(theta)]):');
disp(H_grav);

% Линеаризация: G_lin = dH/dtheta |_{theta=0}
G_lin = double( subs( diff(H_grav, theta_s), theta_s, 0 ) );
disp('G_lin ='); disp(G_lin);

% Эффективные матрицы
Minv  = inv(M0);
G_eff = -Minv * G_lin; % коэффициент при theta
B_eff =  Minv * B_Q; % коэффициент при u
%disp('G_eff ='); disp(G_eff);
%disp('B_eff ='); disp(B_eff);

% Сборка A, B для [theta, thetȧ, v, psi, psi̇] 
A = zeros(5,5);
B = zeros(5,2);

A(1,2) = 1; A(2,1) = G_eff(3); B(2,:) = B_eff(3,:);
A(3,1) = G_eff(1); B(3,:) = B_eff(1,:);
A(4,5) = 1; A(5,1) = G_eff(2); B(5,:) = B_eff(2,:);

disp('A ='); disp(A);
disp('B ='); disp(B);

% Управляемость
Co = ctrb(A, B);
fprintf('rank(Co) = %d (из 5)\n', rank(Co));

% LQR
Q_lqr = diag([100, 10, 10, 100, 10]);
R_lqr = diag([1, 1]);
K = lqr(A, B, Q_lqr, R_lqr);

% Сохраняем результаты линеаризации для фильтра Калмана
save('-mat', 'twip_lin_data.mat', 'G_eff', 'B_eff', 'K');

%% =========== численная симуляция ============

% Числовые параметры
m_p_v = 10; m_w_v = 0.5; l_v = 0.5; d_v = 0.4; R_w_v = 0.1;
I_x_v = 0.1; I_y_v = 0.1; I_z_v = 0.1; J_w_v = 0.02; g_v = 9.81;


A11 = 2*J_w_v/R_w_v^2 + m_p_v + 2*m_w_v;
A13 = l_v*m_p_v;
A33 = I_y_v + l_v^2*m_p_v;
A22_base = I_z_v + J_w_v*d_v^2/(2*R_w_v^2) + d_v^2*m_w_v/2;
A22_sin2 = I_x_v - I_z_v + l_v^2*m_p_v;

M_num = @(th) [ A11,              0,                  A13*cos(th);
                0,  A22_base + A22_sin2*sin(th)^2,   0;
                A13*cos(th),       0,                  A33 ];
C_nu = @(th, psd, v) [0; l_v*m_p_v*psd*sin(th)*v; 0];

Q_num = @(tL, tR) [ 10*tL + 10*tR;
                    -2*tL +  2*tR;
                    -1*tL  -  1*tR ];

H_num = @(th, psd, thd) [ -l_v*m_p_v*(psd^2 + thd^2)*sin(th);
                           0;
                          -m_p_v*g_v*l_v*sin(th) ];

% ОДУ

function dy = twip_dyn_xy(y, K, M_num, C_nu, Q_num, H_num, v_ref, psi_ref)
    % y = [x; y; psi; theta; v; psid; thetad]
    x_w  = y(1);
    y_w  = y(2);
    ps   = y(3);
    th   = y(4);
    v    = y(5);
    psd  = y(6);
    thd  = y(7);

    % Внутренний LQR
    x_state = [th; thd; v - v_ref; ps - psi_ref; psd];
    u = -K * x_state;

    % Динамика TWIP (sigway)
    Mv  = M_num(th);
    Cv  = C_nu(th, psd, v);
    Hv  = H_num(th, psd, thd);
    Qv  = Q_num(u(1), u(2));

    nu = [v; psd; thd];
    nu_dot = Mv \ (Qv - Cv - Hv);

    % Кинематика в мировой СК
    xd_w = v * cos(ps);
    yd_w = v * sin(ps);

    % Производная состояния 
    dy = [ xd_w;           %  dx/dt
           yd_w;           %  dy/dt
           psd;            %  dpsi/dt
           thd;            %  dtheta/dt
           nu_dot(1);      %  dv/dt
           nu_dot(2);      %  dpsi_dot/dt
           nu_dot(3) ];    %  dtheta_dot/dt
end

% Симуляция
v_ref = 1.0;
psi_ref = 0;

y0 = [0; 0; 0; 0.1; 0; 0; 0];
tspan = [0 10];

% Опции с малым MaxStep для устойчивости RK45 (это я у нейронки спрашивал, что делать с вылетами)
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'MaxStep', 1e-2);

warning('off', 'all');
[t_sim, Y] = ode45(@(t,y) twip_dyn_xy(y, K, M_num, C_nu, Q_num, H_num, v_ref, psi_ref), ...
                   tspan, y0, opts);
warning('on', 'all');

fprintf('Симуляция завершена: %d точек, t = %.3f...%.3f\n', ...
        length(t_sim), t_sim(1), t_sim(end));

%
x_t  = Y(:,1);
y_t  = Y(:,2);
psi  = Y(:,3);
th   = Y(:,4);
v    = Y(:,5);
psd  = Y(:,6);
thd  = Y(:,7);

%% Диагностика
fprintf('\n=== Финальные значения ===\n');
fprintf('x(5)   = %+.4f м\n',  x_t(end));
fprintf('y(5)   = %+.4f м\n',  y_t(end));
fprintf('psi(5) = %+.4f рад\n', psi(end));
fprintf('theta(5) = %+.4f рад\n', th(end));
fprintf('v(5)   = %+.4f м/с\n', v(end));

fprintf('\n=== Максимумы ===\n');
fprintf('max|x|   = %.4f м\n',  max(abs(x_t)));
fprintf('max|y|   = %.4f м\n',  max(abs(y_t)));
fprintf('max|psi| = %.4f рад\n', max(abs(psi)));
fprintf('max|v|   = %.4f м/с\n', max(abs(v)));

% Сохранение
save('-mat', 'twip_result.mat', 't_sim', 'Y');
disp('Данные сохранены в twip_result.mat');

% Если есть NaN/Inf
if any(isnan(Y(:))) || any(isinf(Y(:)))
    bad = find(any(isnan(Y)|isinf(Y), 2), 1);
    fprintf('Первая плохая точка: индекс %d, t = %g\n', bad, t_sim(bad));
    fprintf('Y(%d,:) = ', bad); fprintf('%g ', Y(bad,:)); fprintf('\n');
    fprintf('Y(%d,:) = ', bad-1); fprintf('%g ', Y(bad-1,:)); fprintf('\n');
    warning('Y содержит NaN/Inf — график строить не будем.');
    return; 
end



% Внешний контур «погоня» 

function a = wrapToPi_local(a)
    a = mod(a + pi, 2*pi) - pi;
end

function dy = twip_dyn_xy_goal(y, K, M_num, C_nu, Q_num, H_num, ...
                                x_ref, y_ref, k_rho, v_max, a_max)
    % y = [x; y; psi; theta; v; psid; thetad]
    x_w  = y(1); y_w  = y(2); ps = y(3); th = y(4);
    v    = y(5); psd  = y(6); thd = y(7);

    ex = x_ref - x_w;
    ey = y_ref - y_w;
    rho = sqrt(ex^2 + ey^2);              

        %if rho < 0.15 0.005
        if rho < 0.00005
        % Мёртвая зона: приехали
        v_ref   = 0;
        psi_ref = ps; 
    else
        psi_des = atan2(ey, ex);          
        psi_err = wrapToPi_local(psi_des - ps);

        % Базовая скорость и торможение
        v_des = min(k_rho * rho, v_max);
        v_brake = sqrt(2 * a_max * rho);
        v_ref = min(v_des, v_brake);
        
        % Обработка курса
        if abs(psi_err) > pi/2
            % Цель сзади или сбоку
            if rho < 1.0
                % Если проскочили
                v_ref = -v_ref; 
                psi_ref = ps; 
            else
                % Если цель далеко сзади
                v_ref = 0;
                psi_ref = ps + psi_err;
            end
        else
            % Цель спереди
            psi_ref = ps + psi_err;
        end
    end
    % Внутренний LQR
    x_state = [th; thd; v - v_ref; ps - psi_ref; psd];
    u = -K * x_state;

    % Динамика TWIP
    Mv  = M_num(th);
    Cv  = C_nu(th, psd, v);
    Hv  = H_num(th, psd, thd);
    Qv  = Q_num(u(1), u(2));

    nu = [v; psd; thd];
    nu_dot = Mv \ (Qv - Cv - Hv);

    % Кинематика
    xd_w = v * cos(ps);
    yd_w = v * sin(ps);

    dy = [ xd_w; yd_w; psd; thd;
           nu_dot(1); nu_dot(2); nu_dot(3) ];
end

% Параметры внешнего контура
fprintf("\nКоординаты финиша\n");
x_ref = input("x= ");
y_ref = input ("y= ");
%x_ref = -3.0;   % цель по x, м
%y_ref = -1.0;    % цель по y, м
k_rho = 1.0;      % 1/с — насколько быстро разгоняться к цели
k_psi = 2.0;      % безразмерный — насколько резко доворачивать
v_max = 1.5;      % м/с — ограничение скорости

%% Симуляция
y0 = [0; 0; 0; 0; 0; 0; 0];   % старт в (0,0), стоит вертикально
tspan = [0 15];
opts  = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'MaxStep', 1e-2);

warning('off', 'all');
a_max = 0.8;  % Максимальное замедление, м/с^2

[t_sim, Y] = ode45(@(t,y) twip_dyn_xy_goal(y, K, M_num, C_nu, Q_num, H_num, ...
                                            x_ref, y_ref, k_rho, v_max, a_max), ...
                   tspan, y0, opts);

%Распаковка
x_t = Y(:,1);
y_t = Y(:,2);
psi = Y(:,3);
th  = Y(:,4);
v   = Y(:,5);

%% --- Диагностика ---
fprintf('\n=== Финальные значения ===\n');
fprintf('x(15)   = %+.4f м (цель %.2f)\n', x_t(end), x_ref);
fprintf('y(15)   = %+.4f м (цель %.2f)\n', y_t(end), y_ref);
fprintf('rho(15) = %.4f м (расстояние до цели)\n', ...
        sqrt((x_ref-x_t(end))^2 + (y_ref-y_t(end))^2));
fprintf('psi(15) = %+.4f рад\n', psi(end));
fprintf('theta(15) = %+.5f рад\n', th(end));
fprintf('v(15)   = %+.4f м/с\n', v(end));

fprintf('\n=== Когда доехали ===\n');
rho_t = sqrt((x_ref - x_t).^2 + (y_ref - y_t).^2);
idx_arr = find(rho_t < 0.1, 1);
if ~isempty(idx_arr)
    fprintf('rho < 0.1 м впервые при t = %.2f с\n', t_sim(idx_arr));
else
    fprintf('За 15 с до цели не добрались\n');
end

%% --- Графики ---
f = figure('visible', 'off');

% 1) Траектория
subplot(2,2,1);
plot(x_t, y_t, 'b-', 'LineWidth', 1.5); hold on;
plot(x_t(1), y_t(1), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
plot(x_ref, y_ref, 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r');
plot(x_t(end), y_t(end), 'ks', 'MarkerSize', 8);
grid on; axis equal;
xlabel('x, м'); ylabel('y, м');
title('Траектория к цели');
%legend('путь', 'старт', 'цель', 'финиш', 'Location', 'best');

% 2) Расстояние до цели
subplot(2,2,2);
plot(t_sim, rho_t, 'b-', 'LineWidth', 1.5);
grid on;
xlabel('t, с'); ylabel('м');
title('\rho(t) — расстояние до цели');

% 3) psi и theta
subplot(2,2,3);
plot(t_sim, psi, 'b-', t_sim, th, 'r--', 'LineWidth', 1.5);
grid on; legend('\psi', '\theta');
xlabel('t, с'); ylabel('рад');
title('Углы');

% 4) v(t) и v_ref(t)
subplot(2,2,4);
plot(t_sim, v, 'k-', 'LineWidth', 1.5); hold on;
grid on;
xlabel('t, с'); ylabel('м/с');
title('Скорость v(t)');

print(f, 'twip_goal_result.png', '-dpng', '-r120');
close(f);
disp('График сохранён в twip_goal_result.png');


%% ============ Построение в off-screen ============

f = figure('visible', 'off');

% 1) Траектория в плоскости (x, y)
subplot(2,2,1);
plot(x_t, y_t, 'b-', 'LineWidth', 1.5); hold on;
plot(x_t(1), y_t(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
plot(x_t(end), y_t(end), 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
grid on; axis equal;
xlabel('x, м'); ylabel('y, м');
title('Траектория (вид сверху)');
legend('путь', 'старт', 'финиш', 'Location', 'best');

% 2) x(t), y(t)
subplot(2,2,2);
plot(t_sim, x_t, 'b-', t_sim, y_t, 'r--', 'LineWidth', 1.5);
grid on; legend('x(t)', 'y(t)');
xlabel('t, с'); ylabel('м');
title('Декартовы координаты');

% 3) psi(t), theta(t)
subplot(2,2,3);
plot(t_sim, psi, 'b-', t_sim, th, 'r--', 'LineWidth', 1.5);
grid on; legend('\psi', '\theta');
xlabel('t, с'); ylabel('рад');
title('Углы');

% 4) v(t)
subplot(2,2,4);
plot(t_sim, v, 'k-', 'LineWidth', 1.5);
grid on;
xlabel('t, с'); ylabel('м/с');
title('Продольная скорость v');

print(f, 'twip_xy_result.png', '-dpng', '-r120');
close(f);
disp('График сохранён в twip_xy_result.png');