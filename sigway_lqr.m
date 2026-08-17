clear; clc; close all;
pkg load control

% Коэффициенты для LQR

ygol = 100;
v_ygol = 10;
x = 10;
v_x = 10;
R = 1;  % Вес управления


% Коэффициенты для симуляции

x0 = [0.1; 0; 0; 0]; % Начальные условия
t = 0:0.01:5; %


% Физ параметры

g = 9,81;
M = 10; %платформы
m = 1; %колёс (в сумме)
l = 0.5; % от оси до колёс
i = 0.1; %момент инерции относительно оси колёс
j = 0.02; % суммарный момент
R_w = 0.1; % радиус колёс


%Расчёт коэффициентов для линеаризации

M0= m + M + j/((R_w)^2);
Delta = M0*i - (m*l)^2;


% Коэффициенты матриц А и В

a21 = (M0 * m * g * l)/Delta;
a41 = -((m^2) * g * (l^2))/Delta;
b21 = -(M0 + m*l/R_w) / Delta;
b41 = (i/R_w + m*l)/Delta;


%Матрицы

A = [0, 1, 0, 0;
        a21, 0, 0, 0;
        0, 0, 0, 1;
        a41, 0, 0, 0];
        
B = [0;
        b21;
        0;
        b41];

        
 % Проверка управляемости
 
Co = ctrb(A, B);
rank_Co = rank(Co);
disp(['Ранг матрицы управляемости: ', num2str(rank_Co)]);

if rank_Co == size(A, 1)
    disp('Система полностью управляема.');
else
    disp('Система не полностью управляема! Проверьте модель.');
end


% LQR

Q = diag([ygol, v_ygol, x, v_x]);
R = R;

K = lqr(A, B, Q, R);


% Симуляция
A_cl = A - B*K;
sys_cl = ss(A_cl, B, eye(4), 0);
[y, t_out, x_out] = initial(sys_cl, x0, t);

% Управляющий сигнал u(t) = -K*x(t)
u = -K * x_out';


% График угла и положения
subplot(2,1,1);
plot(t_out, x_out(:,1), 'b-', 'LineWidth', 2);
hold on;
plot(t_out, x_out(:,3), 'r--', 'LineWidth', 2);
grid on;
legend('θ (рад)', 'x (м)');
title('Состояния системы');
xlabel('Время, с');
ylabel('Значение');

% График управления
subplot(2,1,2);
plot(t_out, u, 'k-', 'LineWidth', 2);
grid on;
title('Управляющий сигнал u(t)');
xlabel('Время, с');
ylabel('Момент, Н·м');