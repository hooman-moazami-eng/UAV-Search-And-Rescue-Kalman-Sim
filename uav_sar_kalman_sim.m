%% uav_sar_kalman_sim.m
% Vision-Based UAV Search & Rescue (SAR) Simulation with Linear Kalman Filter
% Author: Hooman Moazami (ORCID: 0009-0006-5404-8909)
%
% Key cleanups applied over initial draft:
%  1. Removed placeholder author/journal header fields.
%  2. Added fixed RNG seed for reproducibility.
%  3. Tracks BOTH raw camera measurement RMSE AND Kalman-filtered estimate RMSE.
%  4. Saves publication-ready PNG figures into figures/.

clc; clear; close all;

%% ---------------- Configuration ----------------
rng(42);
ENABLE_LIVE_ANIM = true;
if exist('figures', 'dir') ~= 7
    mkdir('figures');
end

area_w = 800;      % pixels
area_h = 600;      % pixels
num_steps = 1200;
dt = 0.2;          % display time step (s)

target_init = [200, 450];
target_vel = [0.8, -0.2];
target_process_noise = 0.6;

uav_pos = [400, 100];
uav_speed_max = 5.5;
uav_mode = 'SEARCH';
uav_arrival_radius = 15;

cam_fov_w = 220;
cam_fov_h = 160;
cam_fov_offset = [0, 0];
cam_detection_prob = 0.95;
cam_false_positive_rate = 0.02;

strip_w = 150;
margin = 40;

% Constant-velocity Kalman filter matrices
A = [1 0 dt 0;
     0 1 0 dt;
     0 0 1 0;
     0 0 0 1];
H = [1 0 0 0;
     0 1 0 0];
Q = 1e-1 * eye(4);
R = 10 * eye(2);
P = 100 * eye(4);
xk = [0; 0; 0; 0];
kalman_active = false;

%% ---------------- Lawnmower Waypoints ----------------
waypoints = [];
x_left = margin;
x_right = area_w - margin;
y = margin;
dir_flag = 1;
while y <= area_h - margin
    if dir_flag == 1
        waypoints = [waypoints; x_left, y; x_right, y];
    else
        waypoints = [waypoints; x_right, y; x_left, y];
    end
    y = y + strip_w;
    dir_flag = -dir_flag;
end
wp_index = 1;

uav_trace = nan(num_steps, 2);
target_trace = nan(num_steps, 2);
kf_trace = nan(num_steps, 2);
detection_history = false(num_steps, 1);

target_pos = target_init;
target_vel_inst = target_vel;

rescue_time = NaN;
total_detections = 0;
raw_meas_errors = [];
kf_est_errors = [];
steps_executed = 0;

if ENABLE_LIVE_ANIM
    fig_main = figure('Name', 'UAV Search & Rescue Simulation', 'Color', 'w');
    ax = axes(fig_main);
    axis(ax, [0 area_w 0 area_h]);
    set(ax, 'YDir', 'reverse');
    hold(ax, 'on'); box(ax, 'on');
end

%% ---------------- Simulation Loop ----------------
for step = 1:num_steps
    steps_executed = step;

    % Target random-walk motion
    target_vel_inst = target_vel_inst + target_process_noise * randn(1, 2);
    target_pos = target_pos + target_vel_inst;
    target_pos = max([1, 1], min([area_w, area_h], target_pos));

    % UAV guidance
    if strcmp(uav_mode, 'SEARCH')
        if wp_index > size(waypoints, 1), wp_index = 1; end
        to_wp = waypoints(wp_index, :) - uav_pos;
        if norm(to_wp) < 8
            wp_index = wp_index + 1;
        else
            uav_pos = uav_pos + (to_wp / (norm(to_wp) + eps)) * uav_speed_max;
        end
    elseif strcmp(uav_mode, 'TRACK')
        if kalman_active
            pred = H * (A * xk);
            to_pred = pred' - uav_pos;
            if norm(to_pred) > 1
                uav_pos = uav_pos + (to_pred / norm(to_pred)) * uav_speed_max;
            end
        else
            to_target = target_pos - uav_pos;
            uav_pos = uav_pos + (to_target / (norm(to_target) + eps)) * (uav_speed_max * 0.6);
        end
    end

    % Simulated camera FOV & detection
    fov_cx = uav_pos(1) + cam_fov_offset(1);
    fov_cy = uav_pos(2) + cam_fov_offset(2);
    fov_rect = [fov_cx - cam_fov_w/2, fov_cy - cam_fov_h/2, cam_fov_w, cam_fov_h];
    in_fov = target_pos(1) >= fov_rect(1) && target_pos(1) <= fov_rect(1) + fov_rect(3) && ...
             target_pos(2) >= fov_rect(2) && target_pos(2) <= fov_rect(2) + fov_rect(4);

    detected = false;
    meas = [];
    if in_fov && rand() < cam_detection_prob
        meas = target_pos' + [sqrt(R(1,1)) * randn; sqrt(R(2,2)) * randn];
        detected = true;
    elseif ~in_fov && rand() < cam_false_positive_rate
        xmin = max(1, fov_rect(1)); xmax = min(area_w, fov_rect(1) + fov_rect(3));
        ymin = max(1, fov_rect(2)); ymax = min(area_h, fov_rect(2) + fov_rect(4));
        if xmin <= xmax && ymin <= ymax
            sx = xmin + rand() * (xmax - xmin);
            sy = ymin + rand() * (ymax - ymin);
            meas = [sx; sy] + [sqrt(R(1,1)) * randn; sqrt(R(2,2)) * randn];
            detected = true;
        end
    end
    detection_history(step) = detected;

    % Kalman filter update
    if detected
        if ~kalman_active
            xk = [meas(1); meas(2); 0; 0];
            P = 50 * eye(4);
            kalman_active = true;
        else
            xk = A * xk;
            P = A * P * A' + Q;
            K = (P * H') / (H * P * H' + R);
            xk = xk + K * (meas - H * xk);
            P = (eye(4) - K * H) * P;
            P = 0.5 * (P + P');
        end
        uav_mode = 'TRACK';
        total_detections = total_detections + 1;
        raw_meas_errors(end + 1) = norm(meas' - target_pos);
        kf_est_errors(end + 1) = norm((H * xk)' - target_pos);
    elseif kalman_active
        xk = A * xk;
        P = A * P * A' + Q;
    end

    if strcmp(uav_mode, 'TRACK') && kalman_active
        if norm((H * xk)' - uav_pos) < uav_arrival_radius
            uav_mode = 'RESCUED';
            rescue_time = step * dt;
        end
    end

    uav_trace(step, :) = uav_pos;
    target_trace(step, :) = target_pos;
    if kalman_active
        kf_trace(step, :) = (H * xk)';
    end

    if ENABLE_LIVE_ANIM && (mod(step, 5) == 0 || strcmp(uav_mode, 'RESCUED'))
        cla(ax);
        plot(ax, waypoints(:,1), waypoints(:,2), 'k:', 'LineWidth', 0.8);
        plot(ax, uav_trace(1:step,1), uav_trace(1:step,2), 'b-', 'LineWidth', 1.2);
        plot(ax, target_trace(1:step,1), target_trace(1:step,2), 'r--', 'LineWidth', 1.2);
        if kalman_active
            plot(ax, kf_trace(1:step,1), kf_trace(1:step,2), 'm-.', 'LineWidth', 1.0);
        end
        plot(ax, target_pos(1), target_pos(2), 'rs', 'MarkerSize', 9, 'MarkerFaceColor', 'r');
        plot(ax, uav_pos(1), uav_pos(2), 'bd', 'MarkerSize', 9, 'MarkerFaceColor', 'b');
        rectangle(ax, 'Position', fov_rect, 'EdgeColor', 'g', 'LineWidth', 1.2);
        title(ax, sprintf('UAV Search & Rescue | t = %.1f s | Mode: %s', step * dt, uav_mode));
        xlabel(ax, 'X [px]'); ylabel(ax, 'Y [px]');
        legend(ax, 'Waypoints', 'UAV', 'Target', 'KF Est.', 'Location', 'southoutside', 'Orientation', 'horizontal');
        drawnow limitrate;
    end

    if strcmp(uav_mode, 'RESCUED')
        break;
    end
end

%% ---------------- Summary & Figure Exports ----------------
if ENABLE_LIVE_ANIM
    exportgraphics(fig_main, fullfile('figures', 'sar_trajectory.png'), 'Resolution', 150);
end

fig_det = figure('Name', 'Detection Timeline', 'Color', 'w');
stairs((1:steps_executed) * dt, detection_history(1:steps_executed), 'LineWidth', 1.2);
xlabel('Time [s]'); ylabel('Detection (1=yes, 0=no)');
title('Simulated Camera Detection Timeline');
ylim([-0.1 1.1]); grid on;
exportgraphics(fig_det, fullfile('figures', 'detection_timeline.png'), 'Resolution', 150);

fprintf('\n============================================================\n');
fprintf('     UAV SEARCH & RESCUE (SAR) SIMULATION SUMMARY\n');
fprintf('============================================================\n');
fprintf('Steps Executed:     %d (%.1f s)\n', steps_executed, steps_executed * dt);
fprintf('Total Detections:   %d\n', total_detections);
if ~isempty(raw_meas_errors)
    fprintf('Raw Sensor RMSE:    %.2f px\n', sqrt(mean(raw_meas_errors.^2)));
    fprintf('Kalman Est. RMSE:   %.2f px\n', sqrt(mean(kf_est_errors.^2)));
end
if ~isnan(rescue_time)
    fprintf('Status:             RESCUED at %.2f s\n', rescue_time);
else
    fprintf('Status:             Target not reached within horizon\n');
end
fprintf('============================================================\n');
