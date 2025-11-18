%% 穹顶多探头暗室传递函数仿真（球坐标探头方向图版）
% 作者: 通信电磁MATLAB专家
% 功能: 计算从2048个双极化探头到静区采样点的传递函数，采用球坐标表示探头方向图
% 版本: 4.1 - 增加Ez分量传递函数

clear; clc; close all;

%% ==================== 系统参数定义 ====================
% 几何参数
R_dome = 50;                    % 穹顶半径 (m)
N_probes = 2048;               % 探头数量
R_qz = 0.2;                    % 静区半径 (m)
dx_sample = 0.02;               % 采样间距 (m)

% 电磁参数
freq = 2.4e9;                  % 工作频率 (Hz)
c0 = 299792458;                % 光速 (m/s)
lambda = c0 / freq;            % 波长 (m)
k = 2*pi / lambda;             % 波数 (rad/m)

% 探头方向图参数（球坐标系）
theta_3dB = 65;                % Theta方向3dB波束宽度 (度)
phi_3dB = 65;                  % Phi方向3dB波束宽度 (度)
SLA_V = 30;                    % 旁瓣衰减 (dB)
A_max = 30;                    % 最大衰减 (dB)
G_E_max = 8;                   % 最大方向性增益 (dBi)

% 极化隔离度参数
XPD_theta_dB = 25;             % Theta极化隔离度 (dB)
XPD_phi_dB = 25;               % Phi极化隔离度 (dB)

fprintf('=== 穹顶多探头暗室仿真系统（球坐标探头方向图版） ===\n');
fprintf('穹顶半径: %.1f m\n', R_dome);
fprintf('探头数量: %d (双极化)\n', N_probes);
fprintf('静区半径: %.1f m\n', R_qz);
fprintf('采样间距: %.2f m\n', dx_sample);
fprintf('工作频率: %.2f GHz\n', freq/1e9);
fprintf('波长: %.4f m\n', lambda);
fprintf('Theta极化隔离度: %.1f dB\n', XPD_theta_dB);
fprintf('Phi极化隔离度: %.1f dB\n', XPD_phi_dB);
fprintf('==================================================\n');

%% ==================== 生成探头位置（球坐标定义）====================
fprintf('正在生成探头位置...\n');

phi_golden = (sqrt(5) - 1) / 2;
N_total = 2 * N_probes;
probe_positions = zeros(N_probes, 3);
valid_count = 0;
n = 1;

while valid_count < N_probes && n <= N_total
    z_n = (2*n - 1) / N_total - 1;
    if z_n >= 0  % 仅保留上半球
        x_n = sqrt(1 - z_n^2) * cos(2*pi*n*phi_golden);
        y_n = sqrt(1 - z_n^2) * sin(2*pi*n*phi_golden);
        valid_count = valid_count + 1;
        probe_positions(valid_count, :) = R_dome * [x_n, y_n, z_n];
    end
    n = n + 1;
end

% 补充生成（如果需要）
if valid_count < N_probes
    warning('补充随机点以满足探头数量要求');
    while valid_count < N_probes
        theta = acos(rand());  % [0, pi/2]
        phi = 2*pi*rand();
        x = sin(theta)*cos(phi);
        y = sin(theta)*sin(phi);
        z = cos(theta);
        valid_count = valid_count + 1;
        probe_positions(valid_count, :) = R_dome * [x, y, z];
    end
end

fprintf('探头位置生成完成: %d个探头\n', N_probes);

%% ==================== 生成静区采样点（笛卡尔坐标）====================
fprintf('正在生成静区采样点...\n');

coord_range = -R_qz:dx_sample:R_qz;
[X, Y, Z] = meshgrid(coord_range, coord_range, coord_range);
all_points = [X(:), Y(:), Z(:)];
distances = sqrt(sum(all_points.^2, 2));
sample_positions = all_points(distances <= R_qz, :);
N_samples = size(sample_positions, 1);

fprintf('静区采样点生成完成: %d个采样点\n', N_samples);

%% ==================== 初始化传递函数矩阵 ====================
% 传递函数矩阵定义：
% H_theta_Ex: 探头Theta极化端口 → 静区Ex极化
% H_theta_Ey: 探头Theta极化端口 → 静区Ey极化
% H_theta_Ez: 探头Theta极化端口 → 静区Ez极化
% H_phi_Ex:   探头Phi极化端口   → 静区Ex极化
% H_phi_Ey:   探头Phi极化端口   → 静区Ey极化
% H_phi_Ez:   探头Phi极化端口   → 静区Ez极化

H_theta_Ex = zeros(N_samples, N_probes) + 1j*zeros(N_samples, N_probes);
H_theta_Ey = zeros(N_samples, N_probes) + 1j*zeros(N_samples, N_probes);
H_theta_Ez = zeros(N_samples, N_probes) + 1j*zeros(N_samples, N_probes);
H_phi_Ex = zeros(N_samples, N_probes) + 1j*zeros(N_samples, N_probes);
H_phi_Ey = zeros(N_samples, N_probes) + 1j*zeros(N_samples, N_probes);
H_phi_Ez = zeros(N_samples, N_probes) + 1j*zeros(N_samples, N_probes);

%% ==================== 主循环：计算传递函数 ====================
fprintf('开始计算传递函数...\n');

for p = 1:N_probes
    if mod(p, 200) == 0 || p == 1
        fprintf('处理探头 %d / %d (%.1f%%)\n', p, N_probes, 100*p/N_probes);
    end
    
    probe_p = probe_positions(p, :);
    
    % 计算探头本地球坐标系
    [r_hat, theta_hat, phi_hat] = calculate_probe_spherical_coordinate_system(probe_p);
    
    for s = 1:N_samples
        sample_s = sample_positions(s, :);
        r_vec = sample_s - probe_p;
        distance = norm(r_vec);
        
        if distance < 1e-6
            continue;
        end
        
        r_unit = r_vec / distance;
        
        % 计算在探头球坐标系中的角度
        [theta_deg, phi_deg] = calculate_spherical_angles(r_unit, r_hat, theta_hat, phi_hat);
        
        % 计算探头方向图增益（球坐标表示）
        [G_theta_linear, G_phi_linear] = calculate_probe_pattern_gain(theta_deg, phi_deg, ...
            theta_3dB, phi_3dB, SLA_V, A_max, G_E_max, XPD_theta_dB, XPD_phi_dB);
        
        % 自由空间传播因子
        path_factor = exp(-1j * k * distance) / (4 * pi * distance);
        
        % 计算Theta极化端口激励时的电场
        E_theta_global = calculate_theta_polarization_field(r_unit, theta_hat, phi_hat, ...
            G_theta_linear, G_phi_linear, path_factor, XPD_theta_dB);
        
        % 计算Phi极化端口激励时的电场  
        E_phi_global = calculate_phi_polarization_field(r_unit, theta_hat, phi_hat, ...
            G_theta_linear, G_phi_linear, path_factor, XPD_phi_dB);
        
        % 存储传递函数（投影到静区Ex、Ey和Ez极化）
        H_theta_Ex(s, p) = E_theta_global(1);  % Theta端口 → Ex分量
        H_theta_Ey(s, p) = E_theta_global(2);  % Theta端口 → Ey分量
        H_theta_Ez(s, p) = E_theta_global(3);  % Theta端口 → Ez分量
        H_phi_Ex(s, p) = E_phi_global(1);      % Phi端口 → Ex分量
        H_phi_Ey(s, p) = E_phi_global(2);      % Phi端口 → Ey分量
        H_phi_Ez(s, p) = E_phi_global(3);      % Phi端口 → Ez分量
    end
end

fprintf('传递函数计算完成!\n');

%% ==================== 结果保存 ====================
fprintf('保存结果到文件...\n');

save('dome_chamber_results_spherical.mat', ...
    'H_theta_Ex', 'H_theta_Ey', 'H_theta_Ez', 'H_phi_Ex', 'H_phi_Ey', 'H_phi_Ez', ...
    'probe_positions', 'sample_positions', 'freq', 'R_dome', 'R_qz', ...
    'N_probes', 'N_samples', 'dx_sample', 'lambda', ...
    'XPD_theta_dB', 'XPD_phi_dB', '-v7.3');

fprintf('结果已保存!\n');

%% ==================== 可视化1: 暗室探头分布 ====================
figure('Position', [100, 100, 800, 700]);
scatter3(probe_positions(:,1), probe_positions(:,2), probe_positions(:,3), ...
    30, 'r', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
hold on;

% 绘制穹顶半球面
[x_dome, y_dome, z_dome] = sphere(80);
z_dome(z_dome < 0) = NaN;  % 只保留上半球
surf(R_dome*x_dome, R_dome*y_dome, R_dome*z_dome, ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none', 'FaceColor', [0.5, 0.8, 1]);

% 绘制静区球体轮廓
[x_qz, y_qz, z_qz] = sphere(40);
surf(R_qz*x_qz, R_qz*y_qz, R_qz*z_qz, ...
    'FaceAlpha', 0.1, 'EdgeColor', [0, 0, 1], 'FaceColor', 'none', 'LineWidth', 1);

axis equal; grid on;
xlabel('X (m)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Y (m)', 'FontSize', 12, 'FontWeight', 'bold');
zlabel('Z (m)', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('穹顶暗室探头分布 (N=%d)', N_probes), 'FontSize', 14, 'FontWeight', 'bold');
legend('探头位置', '穹顶半球面', '静区边界', 'Location', 'best');
view(45, 30);
colormap(jet);

%% ==================== 可视化2: 探头方向图示例 ====================
figure('Position', [100, 100, 1600, 600]);

% 选择示例探头
probe_idx = 400;
probe_pos = probe_positions(probe_idx, :);
[r_hat, theta_hat, phi_hat] = calculate_probe_spherical_coordinate_system(probe_pos);

% 生成方向图数据
theta_range = 0:2:180;
phi_range = -180:2:180;

[THETA, PHI] = meshgrid(theta_range, phi_range);

G_theta_plot = zeros(size(THETA));
G_phi_plot = zeros(size(THETA));

for i = 1:numel(THETA)
    theta_val = THETA(i);
    phi_val = PHI(i);
    [G_theta_plot(i), G_phi_plot(i)] = calculate_probe_pattern_gain(theta_val, phi_val, ...
        theta_3dB, phi_3dB, SLA_V, A_max, G_E_max, XPD_theta_dB, XPD_phi_dB);
end

G_theta_dB = 10*log10(G_theta_plot);
G_phi_dB = 10*log10(G_phi_plot);

% 子图1: Theta极化方向图
subplot(1, 2, 1);
surf(THETA, PHI, G_theta_dB, 'EdgeColor', 'none');
xlabel('Theta (度)'); ylabel('Phi (度)'); zlabel('增益 (dBi)');
title('Theta极化方向图', 'FontSize', 12, 'FontWeight', 'bold');
colorbar; colormap(jet);
view(45, 30);

% 子图2: Phi极化方向图
subplot(1, 2, 2);
surf(THETA, PHI, G_phi_dB, 'EdgeColor', 'none');
xlabel('Theta (度)'); ylabel('Phi (度)'); zlabel('增益 (dBi)');
title('Phi极化方向图', 'FontSize', 12, 'FontWeight', 'bold');
colorbar; colormap(jet);
view(45, 30);

sgtitle('探头球坐标方向图', 'FontSize', 14, 'FontWeight', 'bold');

%% ==================== 可视化3: 传递函数幅度分布示例 ====================
figure('Position', [100, 100, 1600, 600]);

% 选择一个探头作为示例
probe_idx = 2000;

% 子图1: Theta→Ex传递函数
subplot(2, 2, 1);
H_magnitude_theta_Ex = 20*log10(abs(H_theta_Ex(:, probe_idx)) );
scatter3(sample_positions(:,1), sample_positions(:,2), sample_positions(:,3), ...
    25, H_magnitude_theta_Ex, 'filled');
cb1 = colorbar;
ylabel(cb1, '幅度 (dB)', 'FontSize', 11);
axis equal; grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title(sprintf('Theta→Ex 传递函数幅度 (探头#%d)', probe_idx), 'FontSize', 12, 'FontWeight', 'bold');
view(45, 30);

% 子图2: Theta→Ez传递函数
subplot(2, 2, 2);
H_magnitude_theta_Ez = 20*log10(abs(H_theta_Ez(:, probe_idx)) + 1e-12);
scatter3(sample_positions(:,1), sample_positions(:,2), sample_positions(:,3), ...
    25, H_magnitude_theta_Ez, 'filled');
cb2 = colorbar;
ylabel(cb2, '幅度 (dB)', 'FontSize', 11);
axis equal; grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title(sprintf('Theta→Ez 传递函数幅度 (探头#%d)', probe_idx), 'FontSize', 12, 'FontWeight', 'bold');
view(45, 30);

% 子图1: Phi→Ex传递函数
subplot(2, 2, 3);
H_magnitude_theta_Ex = 20*log10(abs(H_phi_Ex(:, probe_idx)) );
scatter3(sample_positions(:,1), sample_positions(:,2), sample_positions(:,3), ...
    25, H_magnitude_theta_Ex, 'filled');
cb1 = colorbar;
ylabel(cb1, '幅度 (dB)', 'FontSize', 11);
axis equal; grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title(sprintf('Phi→Ex 传递函数幅度 (探头#%d)', probe_idx), 'FontSize', 12, 'FontWeight', 'bold');
view(45, 30);

% 子图2: Phi→Ez传递函数
subplot(2, 2, 4);
H_magnitude_theta_Ez = 20*log10(abs(H_phi_Ez(:, probe_idx)) + 1e-12);
scatter3(sample_positions(:,1), sample_positions(:,2), sample_positions(:,3), ...
    25, H_magnitude_theta_Ez, 'filled');
cb2 = colorbar;
ylabel(cb2, '幅度 (dB)', 'FontSize', 11);
axis equal; grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title(sprintf('Phi→Ez 传递函数幅度 (探头#%d)', probe_idx), 'FontSize', 12, 'FontWeight', 'bold');
view(45, 30);

sgtitle('静区内传递函数幅度分布', 'FontSize', 14, 'FontWeight', 'bold');

% ==================== 可视化4: 传递函数相位分布示例 ====================
figure('Position', [100, 100, 1600, 600]);

% 子图1: Theta→Ex传递函数相位
subplot(1, 2, 1);
H_phase_theta_Ex = rad2deg(angle(H_theta_Ex(:, probe_idx)) );
scatter3(sample_positions(:,1), sample_positions(:,2), sample_positions(:,3), ...
    25, H_phase_theta_Ex, 'filled');
cb1 = colorbar;
ylabel(cb1, '相位 (deg)', 'FontSize', 11);
axis equal; grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title(sprintf('Theta→Ex 传递函数相位 (探头#%d)', probe_idx), 'FontSize', 12, 'FontWeight', 'bold');
view(45, 30);

% 子图2: Theta→Ez传递函数相位
subplot(1, 2, 2);
H_phase_theta_Ez = rad2deg(angle(H_theta_Ez(:, probe_idx)) + 1e-12);
scatter3(sample_positions(:,1), sample_positions(:,2), sample_positions(:,3), ...
    25, H_phase_theta_Ez, 'filled');
cb2 = colorbar;
ylabel(cb2, '相位 (deg)', 'FontSize', 11);
axis equal; grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title(sprintf('Theta→Ez 传递函数相位 (探头#%d)', probe_idx), 'FontSize', 12, 'FontWeight', 'bold');
view(45, 30);

sgtitle('静区内传递函数相位分布', 'FontSize', 14, 'FontWeight', 'bold');

%% ==================== 可视化5: 传递函数矩阵结构 ====================
figure('Position', [100, 100, 1200, 800]);

% 显示传递函数矩阵的幅度（对数刻度）
subplot(2, 3, 1);
imagesc(20*log10(abs(H_theta_Ex) + 1e-12));
colorbar; title('Theta→Ex 传递函数幅度 (dB)');
xlabel('探头索引'); ylabel('采样点索引');

subplot(2, 3, 2);
imagesc(20*log10(abs(H_theta_Ey) + 1e-12));
colorbar; title('Theta→Ey 传递函数幅度 (dB)');
xlabel('探头索引'); ylabel('采样点索引');

subplot(2, 3, 3);
imagesc(20*log10(abs(H_theta_Ez) + 1e-12));
colorbar; title('Theta→Ez 传递函数幅度 (dB)');
xlabel('探头索引'); ylabel('采样点索引');

subplot(2, 3, 4);
imagesc(20*log10(abs(H_phi_Ex) + 1e-12));
colorbar; title('Phi→Ex 传递函数幅度 (dB)');
xlabel('探头索引'); ylabel('采样点索引');

subplot(2, 3, 5);
imagesc(20*log10(abs(H_phi_Ey) + 1e-12));
colorbar; title('Phi→Ey 传递函数幅度 (dB)');
xlabel('探头索引'); ylabel('采样点索引');

subplot(2, 3, 6);
imagesc(20*log10(abs(H_phi_Ez) + 1e-12));
colorbar; title('Phi→Ez 传递函数幅度 (dB)');
xlabel('探头索引'); ylabel('采样点索引');

sgtitle('传递函数矩阵结构', 'FontSize', 14, 'FontWeight', 'bold');

fprintf('\n=== 仿真完成! ===\n');
fprintf('结果文件: dome_chamber_results_spherical.mat\n');
fprintf('生成图形: 5个独立窗口\n');

%% ==================== 子函数1: 计算探头球坐标系 ====================
function [r_hat, theta_hat, phi_hat] = calculate_probe_spherical_coordinate_system(probe_pos)
    % 修正版本：正确的探头局部坐标系计算
    % 径向单位矢量（指向球心）
    r_hat = -probe_pos / norm(probe_pos);
    
    % 计算探头位置的球坐标角度
    x = probe_pos(1);
    y = probe_pos(2);
    z = probe_pos(3);
    
    % 探头在全局坐标系中的球坐标角度
    theta_probe = acos(z / norm(probe_pos));  % 俯仰角
    phi_probe = atan2(y, x);                 % 方位角
    
    % 计算全局球坐标系的单位矢量
    % r_hat 已经定义（指向球心）
    
    % theta_hat: 俯仰角方向（增加theta的方向）
    theta_hat = [cos(theta_probe)*cos(phi_probe), ...
                 cos(theta_probe)*sin(phi_probe), ...
                 -sin(theta_probe)];
    theta_hat = theta_hat / norm(theta_hat);
    
    % phi_hat: 方位角方向（增加phi的方向）
    phi_hat = [-sin(phi_probe), cos(phi_probe), 0];
    phi_hat = phi_hat / norm(phi_hat);
    
    % 验证正交性
    tolerance = 1e-10;
    if abs(dot(r_hat, theta_hat)) > tolerance
        warning('r_hat和theta_hat不正交，点积: %e', dot(r_hat, theta_hat));
    end
    if abs(dot(r_hat, phi_hat)) > tolerance
        warning('r_hat和phi_hat不正交，点积: %e', dot(r_hat, phi_hat));
    end
    if abs(dot(theta_hat, phi_hat)) > tolerance
        warning('theta_hat和phi_hat不正交，点积: %e', dot(theta_hat, phi_hat));
    end
end

%% ==================== 子函数2: 计算球坐标角度 ====================
function [theta_deg, phi_deg] = calculate_spherical_angles(r_unit, r_hat, theta_hat, phi_hat)
    % 修正版本：正确的局部球坐标角度计算
    
    % 将传播方向转换到探头局部坐标系
    % r_unit: 从探头指向采样点的单位矢量（全局坐标系）
    
    % 计算在局部坐标系中的分量
    r_local_r = dot(r_unit, r_hat);      % 径向分量
    r_local_theta = dot(r_unit, theta_hat); % theta分量
    r_local_phi = dot(r_unit, phi_hat);    % phi分量
    
    % 计算局部球坐标角度
    % theta: 与主瓣方向的夹角（0度表示主瓣方向）
    theta_rad = acos(max(-1, min(1, r_local_r)));
    theta_deg = rad2deg(theta_rad);
    
    % phi: 方位角（在垂直于主瓣的平面内）
    phi_rad = atan2(r_local_phi, r_local_theta);
    phi_deg = rad2deg(phi_rad);
    
    % 确保phi在[0, 360)范围内
    if phi_deg < 0
        phi_deg = phi_deg + 360;
    end
end

%% ==================== 子函数3: 计算探头方向图增益 ====================
function [G_theta_linear, G_phi_linear] = calculate_probe_pattern_gain(theta_deg, phi_deg, ...
    theta_3dB, phi_3dB, SLA_V, A_max, G_E_max, ~, ~)
    
    % 使用坐标变换将波束指向从theta=90调整为theta=0（Z轴方向）
    
    % 将观察方向从Z轴指向的坐标系变换到X轴指向的坐标系
    % 这相当于将坐标系绕Y轴旋转90度
    
    % 将球坐标转换为直角坐标（当前坐标系，Z轴指向）
    x = sind(theta_deg) * cosd(phi_deg);
    y = sind(theta_deg) * sind(phi_deg);
    z = cosd(theta_deg);
    
    % 坐标系变换：绕Y轴旋转90度，使Z轴变为X轴
    % 旋转矩阵: [0, 0, -1; 0, 1, 0; 1, 0, 0]
    x_rot = z;
    y_rot = y;
    z_rot = -x;
    
    % 将旋转后的直角坐标转换回球坐标
    theta_rot = acosd(max(-1, min(1, z_rot)));
    phi_rot = atan2d(y_rot, x_rot);
    
    % 使用变换后的角度计算方向图（保持原方向图公式不变）
    % 垂直切面衰减
    A_dB_vertical = -min(12 * ((theta_rot - 90) / theta_3dB)^2, SLA_V);
    
    % 水平切面衰减
    A_dB_horizontal = -min(12 * (phi_rot / phi_3dB)^2, A_max);
    
    % 3D方向图衰减
    A_dB_3D = -min(-(A_dB_vertical + A_dB_horizontal), A_max);
    
    % Theta极化增益
    G_theta_dB = G_E_max + A_dB_3D;
    G_theta_linear = 10^(G_theta_dB / 10);
    
    % Phi极化增益（考虑极化隔离度）
    G_phi_dB = G_E_max + A_dB_3D;% - XPD_phi_dB;
    G_phi_linear = 10^(G_phi_dB / 10);
end

%% ==================== 子函数4: 计算Theta极化电场 ====================
function E_global = calculate_theta_polarization_field(~, theta_hat, phi_hat, ...
    G_theta_linear, G_phi_linear, path_factor, XPD_theta_dB)
    
    % 主极化分量（Theta方向）
    E_theta_main = sqrt(G_theta_linear) * path_factor;
    
    % 交叉极化分量（Phi方向，考虑隔离度）
    E_theta_cross = sqrt(G_phi_linear) * path_factor * 10^(-XPD_theta_dB/20);
    
    % 总电场矢量（全局坐标系）
    E_global = E_theta_main * theta_hat + E_theta_cross * phi_hat;
    
    % 保留完整的三个分量（包括Ez分量）
    % 不再设置 E_global(3) = 0;
end

%% ==================== 子函数5: 计算Phi极化电场 ====================
function E_global = calculate_phi_polarization_field(~, theta_hat, phi_hat, ...
    G_theta_linear, G_phi_linear, path_factor, XPD_phi_dB)
    
    % 主极化分量（Phi方向）
    E_phi_main = sqrt(G_phi_linear) * path_factor;
    
    % 交叉极化分量（Theta方向，考虑隔离度）
    E_phi_cross = sqrt(G_theta_linear) * path_factor * 10^(-XPD_phi_dB/20);
    
    % 总电场矢量（全局坐标系）
    E_global = E_phi_main * phi_hat + E_phi_cross * theta_hat;
    
    % 保留完整的三个分量（包括Ez分量）
    % 不再设置 E_global(3) = 0;
end