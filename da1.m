function [z, s, w, theta, noise_std, p_ant] = da1(L_paths, SNR_dB, scenario)

% --- Thiết lập các tham số mặc định ---
if nargin < 1
    L_paths = 20;
end
if nargin < 2
    SNR_dB = 15;
end
if nargin < 3
    scenario = 1;
end

% --- 1. Định nghĩa các hằng số  ---
M = 63;           % Số lượng chip trong chuỗi sounding
Tp = 0.5e-9;      % Thời gian 1 chip (0.5 ns)
rollOff = 0.6;    % Hệ số roll-off (beta)
Mr = 10;          % Số lượng anten thu (sensors)
Ts = 2.6667e-11;  % Chu kỳ lấy mẫu
fs = 1/Ts;        % Tần số lấy mẫu (khoảng 37.5 GHz)
N = 10000;        % Số lượng mẫu mỗi anten (10000 tín hiệu)
Tb = N * Ts;      % Thời gian cửa sổ quan sát

% Thông số cho mảng 
Fc = 7e9;         % Tần số sóng mang 
c_light = 3e8;    % Tốc độ ánh sáng 
lambda = c_light / Fc; % Bước sóng (khoảng 0.0428 m)

% --- 2. Tạo tín hiệu phát u(t) ---
% sps = Tp / Ts = (0.5e-9) / (2.6667e-11) = 18.75
% sps phải là số nguyên để upsampling -> làm tròn
sps_float = Tp / Ts;
sps = round(sps_float); % Làm tròn -> 19
fprintf('Chú ý: sps = Tp/Ts = %.2f. Đã làm tròn thành %d.\n', sps_float, sps);

filterSpanInSymbols = 10; % Giả định hợp lý cho độ dài bộ lọc

% a. Tự tạo bộ lọc RRC 
h_rrc = create_rrc_filter(rollOff, filterSpanInSymbols, sps);

% b. Tạo chuỗi chip BPSK ngẫu nhiên
chips = sign(randn(M, 1));

% c. Tự thực hiện upsample (thêm 0)
chips_upsampled = zeros(M * sps, 1);
chips_upsampled(1:sps:end) = chips;

% d. Lọc chuỗi chip để tạo tín hiệu gốc u(t)
u_t_base = conv(chips_upsampled, h_rrc, 'same');
% --------------------------------------------------------
N_signal = length(u_t_base);
if N > N_signal
    % N lớn hơn tín hiệu gốc, chèn 0 vào cuối (zero-padding)
    u_t_padded = [u_t_base; zeros(N - N_signal, 1)];
else
    % Trường hợp N nhỏ hơn hoặc bằng tín hiệu gốc
    u_t_padded = u_t_base(1:N); 
end
t_axis_sample = (0:N-1)' * Ts; % Trục thời gian lấy mẫu

% --- 5. Tạo các tham số kênh (L=20) ---
theta = struct();
% Trễ (tau): Phân bố đều trong [0.03, 0.255] us (Giữ nguyên)
theta.tau = rand(L_paths, 1) * (0.255e-6 - 0.03e-6) + 0.03e-6;
% Góc tới (phi - Azimuth): Phân bố đều trong [-pi/2, pi/2] (Giữ nguyên)
theta.phi = rand(L_paths, 1) * pi - pi/2;

% --- 6. Tạo trọng số đa đường (gains) w_l ---
w = zeros(L_paths, 1);
if scenario == 1
    P = 1; 
    phases = rand(L_paths, 1) * 2 * pi;
    w = sqrt(P) * exp(1j * phases);
else
    tau_s = Tb / 4; 
    P_prime = 1;
    variances = P_prime * exp(-theta.tau / tau_s);
    w = (randn(L_paths, 1) + 1j * randn(L_paths, 1)) / sqrt(2) .* sqrt(variances);
end
% --- 7. Tạo các steering vectors c(phi_l) ---
% Tạo vị trí anten 2D (URA 5x2) trong mặt phẳng xy (z=0)
d_ant = 0.05; % Khoảng cách 5cm
Mx = 5;       % Số anten theo trục x
My = 2;       % Số anten theo trục y
[X_grid, Y_grid] = meshgrid((0:Mx-1)*d_ant, (0:My-1)*d_ant);

% p_ant là ma trận 3xMr, mỗi cột là vị trí [x; y; z] của 1 anten
p_ant = [X_grid(:).'; Y_grid(:).'; zeros(1, Mr)]; 

k = 2 * pi / lambda; % Số sóng
c = zeros(Mr, L_paths);

for l = 1:L_paths
    phi_l = theta.phi(l); % Góc azimuth
    
    % Giả định nguồn tín hiệu cũng ở mặt phẳng xy (elevation = 0)
    % Vector đơn vị chỉ hướng sóng tới
    v_x = cos(phi_l);
    v_y = sin(phi_l);
    
    % Steering vector : c_m = exp(-j * k * (v_x*p_x + v_y*p_y))
    % (p_ant(1,:) là tất cả tọa độ x, p_ant(2,:) là tất cả tọa độ y)
    c(:, l) = exp(-1j * k * (v_x * p_ant(1,:) + v_y * p_ant(2,:)).');
end

% --- 8. Tạo ma trận tín hiệu s ---
s = zeros(Mr * N, L_paths);
for l = 1:L_paths
    t_new = t_axis_sample - theta.tau(l); 
    u_l_t = interp1(t_axis_sample, u_t_padded, t_new, 'linear', 0);
    s_l_matrix = c(:, l) * u_l_t(:).'; 
    s(:, l) = reshape(s_l_matrix.', Mr * N, 1);
end

% --- 9. Tính tín hiệu không nhiễu ---
z_noiseless = s * w;

% --- 10. Tính phương sai nhiễu (noise variance) sigma_xi^2 ---
snr_linear = 10^(SNR_dB / 10);
s_energies = sum(abs(s).^2, 1).'; 
sum_term = sum( (abs(w).^2) .* s_energies );
sigma_sq = (1 / (L_paths * snr_linear)) * sum_term;
noise_std = sqrt(sigma_sq);

% --- 11. Tạo nhiễu và tín hiệu nhận được cuối cùng z ---
noise_vec = (randn(Mr * N, 1) + 1j * randn(Mr * N, 1)) / sqrt(2) * noise_std;
z = z_noiseless + noise_vec;

    % --- HÀM PHỤ ---
    function h_rrc = create_rrc_filter(beta, span, sps)
    % Tạo bộ lọc Raised Cosine 
    % beta:   Hệ số roll-off
    % span:   Độ dài bộ lọc 
    % sps:    Số mẫu trên mỗi ký hiệu
    
    % Tạo trục thời gian
    t = (-span*sps/2 : span*sps/2) / sps;
    h_rrc = zeros(size(t));
    epsilon = 1e-10; 
    
    % Công thức RRC: sinc(t) * cos(pi*beta*t) / (1 - (2*beta*t)^2)
    
    % Trường hợp t = 0
    idx0 = (abs(t) < epsilon);
    h_rrc(idx0) = 1.0;
    
    % Trường hợp kỳ dị t = +/- 1 / (2*beta)
    idx_singularity = (abs(abs(t) - 1/(2*beta)) < epsilon);
    t_sing = t(idx_singularity);
    % Giới hạn tại điểm kỳ dị là (pi/4) * sinc(t)
    h_rrc(idx_singularity) = (pi/4) * (sin(pi*t_sing) ./ (pi*t_sing));
    
    % Các trường hợp khác
    idx_else = ~(idx0 | idx_singularity);
    t_else = t(idx_else);
    
    % sinc(t) * cos_term
    h_rrc(idx_else) = (sin(pi*t_else) ./ (pi*t_else)) .* ...
                      (cos(pi*beta*t_else) ./ (1 - (2*beta*t_else).^2));
    
    % Chuẩn hóa năng lượng bộ lọc về 1 
    h_rrc = h_rrc / norm(h_rrc);
    end
end