clear; 
close all; 
clc;

% --- 1. Thiết lập các tham số cho mô phỏng ---
L_paths = 20;     % Số lượng đường truyền
SNR_dB = 15;      % Tỷ lệ tín hiệu trên nhiễu (dB)
scenario = 1;     % TH 1 (công suất bằng nhau) 

% Các hằng số này phải khớp với các giá trị trong hàm mô phỏng
% để tính toán trục thời gian và reshape tín hiệu z
N = 1000;
Mr = 10;
Ts = 2.6667e-11;  % Chu kỳ lấy mẫu

fprintf('Đang chạy mô phỏng...\n');

% --- 2. Gọi hàm mô phỏng ---

[z, s, w, theta, noise_std, p_ant] = ...
    simulate_channel_vi_a_modified(L_paths, SNR_dB, scenario);

fprintf('Mô phỏng hoàn tất. Đang vẽ kết quả...\n');

% --- 3. Xử lý dữ liệu đầu ra để vẽ ---

% Reshape tín hiệu z từ vector [Mr*N x 1] về ma trận [N x Mr]
% Mỗi cột là tín hiệu tại một anten
z_matrix = reshape(z, [], Mr);
N = size(z_matrix, 1);
% Tạo trục thời gian (tính bằng nano-giây)
t_axis_ns = (0:N-1)' * Ts * 1e9;

% --- 4. Vẽ đồ thị ---

%% Đồ thị 1: Vị trí mảng anten (2D)
figure;
plot(p_ant(1,:), p_ant(2,:), 'bx', 'MarkerSize', 12, 'LineWidth', 2);
title('Vị trí mảng anten (URA 5x2)');
xlabel('Tọa độ X (m)');
ylabel('Tọa độ Y (m)');
grid on;
axis equal; % Đảm bảo tỷ lệ trục x và y bằng nhau
legend('Vị trí Anten');

%% Đồ thị 2: Phân bố đường truyền (Góc tới vs. Trễ)
figure;
% Chuyển đổi trễ sang micro-giây (us)
tau_us = theta.tau * 1e6;
% Vẽ đồ thị tọa độ cực
polarplot(theta.phi, tau_us, 'ro', 'MarkerFaceColor', 'r');
% Chuyển thông tin của 'rlabel' lên 'title'
title('Phân bố đường truyền (Góc tới Azimuth vs. Trễ (µs))');
% rlabel('Trễ (µs)'); % <-- Vô hiệu hóa (comment) dòng này
% ---------------

ax = gca;
ax.ThetaZeroLocation = 'top'; % Đặt 0 độ ở phía trên
ax.ThetaDir = 'clockwise'; % Xoay theo chiều kim đồng hồ

%% Đồ thị 3: Tín hiệu nhận được tại Anten 1
figure;
subplot(2,1,1);
plot(t_axis_ns, real(z_matrix(:, 1)));
title('Tín hiệu nhận được tại Anten 1 (Phần thực)');
xlabel('Thời gian (ns)');
ylabel('Biên độ');
grid on;
xlim([t_axis_ns(1), t_axis_ns(end)]);

subplot(2,1,2);
plot(t_axis_ns, imag(z_matrix(:, 1)));
title('Tín hiệu nhận được tại Anten 1 (Phần ảo)');
xlabel('Thời gian (ns)');
ylabel('Biên độ');
grid on;
xlim([t_axis_ns(1), t_axis_ns(end)]);

%% Đồ thị 4: Cường độ (Biên độ) của các trọng số đường truyền
figure;
L_paths_actual = length(w);
stem(1:L_paths_actual, abs(w), 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
title('Cường độ (Biên độ) của các trọng số đường truyền |w_l|');
xlabel('Chỉ số đường truyền (l)');
ylabel('Biên độ |w_l|');
grid on;
xlim([0, L_paths_actual + 1]);

fprintf('Hoàn tất vẽ đồ thị.\n');