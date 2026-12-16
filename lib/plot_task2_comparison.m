function fig_info = plot_task2_comparison(dx, dy, dt_us, gt_v, dataset_name, query_id, out_dir)
% PLOT_TASK2_COMPARISON Publication-quality 3-panel visualization of Part 1 Task 2:
%   (a) Clean 3D view of the 16 connected neighbors, Plane 1 (orthogonal, 1 ms = 1 px),
%       Plane 2 (OLS time error), perpendicular drop segments to Plane 1, and vertical
%       time-residual segments to Plane 2.
%   (b) Exact 2D vertical cross-section passing through a highlighted event P_k along
%       Plane 1's normal direction, showing the complete closed right triangle
%       (d_perp perpendicular to Plane 1 vs |delta_t_1| vertical to Plane 1) and
%       |delta_t_2| vertical to Plane 2, with EVERY segment ending exactly on its plane
%       and completely inside the plot window.
%   (c) Direct comparison of orthogonal distance d_perp vs vertical time residual |delta_t_2|
%       across all 16 events, illustrating the compression factor cos(theta) = 1/sqrt(a^2+b^2+1).

    dx = double(dx(:));
    dy = double(dy(:));
    dt_us = double(dt_us(:));
    dt_ms = dt_us / 1000.0;
    dt_s  = dt_us * 1e-6;
    n_pts = numel(dx);

    % Fit Plane 1 (orthogonal, 1 ms = 1 px)
    P = [dx, dy, dt_ms];
    [pi1, ~] = fit_plane_orthogonal(P);
    [vx1, vy1] = plane_to_normal_flow(pi1, 1e-3, 1.0);
    n1 = pi1(1:3);
    d1 = pi1(4);
    a1 = -n1(1) / n1(3);
    b1 = -n1(2) / n1(3);
    c1 = -d1 / n1(3);

    signed_orth = P * n1 + d1;
    P_proj1 = P - signed_orth * n1.';
    orth_dists = abs(signed_orth);

    % Fit Plane 2 (OLS timestamp error)
    [vx2, vy2, ~, ~, info2] = fit_plane_ols(dx, dy, dt_s);
    a2 = info2.theta(1) * 1e3; % ms/px
    b2 = info2.theta(2) * 1e3; % ms/px
    c2 = info2.theta(3) * 1e3; % ms
    t_pred1_ms = a1 * dx + b1 * dy + c1;
    t_pred2_ms = a2 * dx + b2 * dy + c2;
    time_res1_ms = abs(dt_ms - t_pred1_ms);
    time_res2_ms = abs(dt_ms - t_pred2_ms);

    g_norm = hypot(a1, b1);
    cos_theta = 1.0 / sqrt(a1^2 + b1^2 + 1.0);

    fig_info = struct( ...
        'dataset', string(dataset_name), ...
        'query_id', query_id, ...
        'gt_v', gt_v, ...
        'v1', [vx1, vy1], ...
        'v2', [vx2, vy2], ...
        'a1_ms_px', a1, 'b1_ms_px', b1, 'c1_ms', c1, ...
        'a2_ms_px', a2, 'b2_ms_px', b2, 'c2_ms', c2, ...
        'slope1_norm', g_norm, ...
        'slope2_norm', hypot(a2, b2), ...
        'orth_scale_factor', cos_theta, ...
        'rms_orth_plane1', sqrt(mean(orth_dists.^2)), ...
        'rms_time_plane1_ms', sqrt(mean(time_res1_ms.^2)), ...
        'rms_time_plane2_ms', sqrt(mean(time_res2_ms.^2)));

    % Choose the clearest event P_k to highlight: large enough d_perp to be clearly
    % visible, while keeping |delta_t_1| and |delta_t_2| moderate so the whole triangle fits!
    score = orth_dists;
    % Prefer points where both residuals are non-trivial and not extreme
    good_idx = find(orth_dists >= 0.4 * max(orth_dists) & time_res1_ms <= 20.0);
    if ~isempty(good_idx)
        [~, sub_i] = max(score(good_idx) ./ (1 + 0.08 * time_res1_ms(good_idx)));
        i_hi = good_idx(sub_i);
    else
        % Fallback (very steep plane like DVSFLOW16): pick a clean upper-middle residual
        [~, ord] = sort(orth_dists, 'descend');
        i_hi = ord(min(3, numel(ord)));
    end

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [60, 60, 1580, 560]);

    col_p1 = [0.00, 0.45, 0.74]; % blue (Plane 1: Orthogonal)
    col_p2 = [0.85, 0.33, 0.10]; % orange-red (Plane 2: OLS)
    col_pt = [0.15, 0.15, 0.15]; % charcoal events
    col_q  = [0.10, 0.62, 0.25]; % green query event
    col_hi = [0.58, 0.08, 0.62]; % purple highlight

    %% Panel (a): Clean 3D View (No Wireframe Clutter, Smooth Quadrilateral Planes)
    ax1 = subplot('Position', [0.045, 0.23, 0.33, 0.65]);
    hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');

    % Compute clean plane patches clipped tightly to the event bounding box
    x_min = min([dx; 0]) - 0.4; x_max = max([dx; 0]) + 0.4;
    y_min = min([dy; 0]) - 0.4; y_max = max([dy; 0]) + 0.4;
    t_pad = max(2.0, 0.18 * (max(dt_ms) - min(dt_ms)));
    z_lo = min([dt_ms; 0; t_pred2_ms; P_proj1(:,3)]) - t_pad;
    z_hi = max([dt_ms; 0; t_pred2_ms; P_proj1(:,3)]) + t_pad;

    % Clip quadrilateral polygon of plane z = a*x + b*y + c to box [x_min,x_max]x[y_min,y_max]x[z_lo,z_hi]
    poly1 = clip_plane_to_box(a1, b1, c1, x_min, x_max, y_min, y_max, z_lo, z_hi);
    poly2 = clip_plane_to_box(a2, b2, c2, x_min, x_max, y_min, y_max, z_lo, z_hi);

    h_s1 = patch(ax1, poly1(:,1), poly1(:,2), poly1(:,3), col_p1, ...
        'FaceAlpha', 0.16, 'EdgeColor', col_p1, 'LineWidth', 1.4, ...
        'DisplayName', sprintf('Plane 1 (Orthogonal): v = (%.1f, %.1f) px/s', vx1, vy1));
    h_s2 = patch(ax1, poly2(:,1), poly2(:,2), poly2(:,3), col_p2, ...
        'FaceAlpha', 0.14, 'EdgeColor', col_p2, 'LineWidth', 1.4, 'LineStyle', '--', ...
        'DisplayName', sprintf('Plane 2 (OLS time error): v = (%.1f, %.1f) px/s', vx2, vy2));

    % Draw residual segments for all 16 events (subtle) and highlighted event (bold)
    h_d1 = gobjects(1);
    h_d2 = gobjects(1);
    for i = 1:n_pts
        lw = 1.1; alpha_c1 = [0.25, 0.60, 0.85]; alpha_c2 = [0.92, 0.55, 0.35];
        if i == i_hi
            lw = 2.6; alpha_c1 = col_p1; alpha_c2 = col_p2;
        end
        hl1 = plot3(ax1, [dx(i), P_proj1(i,1)], [dy(i), P_proj1(i,2)], [dt_ms(i), P_proj1(i,3)], ...
            '-', 'Color', alpha_c1, 'LineWidth', lw);
        hl2 = plot3(ax1, [dx(i), dx(i)], [dy(i), dy(i)], [dt_ms(i), t_pred2_ms(i)], ...
            '--', 'Color', alpha_c2, 'LineWidth', lw);
        if i == i_hi
            h_d1 = hl1; set(h_d1, 'DisplayName', 'Perpendicular drop to Plane 1 (d_\perp)');
            h_d2 = hl2; set(h_d2, 'DisplayName', 'Vertical time residual to Plane 2 (|\delta t_2|)');
        else
            set(hl1, 'HandleVisibility', 'off');
            set(hl2, 'HandleVisibility', 'off');
        end
    end
    scatter3(ax1, P_proj1(:,1), P_proj1(:,2), P_proj1(:,3), 18, col_p1, 'filled', 'HandleVisibility', 'off');
    scatter3(ax1, dx, dy, t_pred2_ms, 18, col_p2, 's', 'filled', 'HandleVisibility', 'off');

    h_pts = scatter3(ax1, dx, dy, dt_ms, 48, col_pt, 'filled', ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.6, 'DisplayName', '16 connected neighbors');
    h_q = scatter3(ax1, 0, 0, 0, 95, col_q, 'p', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.7, 'DisplayName', 'Query event (0, 0, 0)');
    scatter3(ax1, dx(i_hi), dy(i_hi), dt_ms(i_hi), 110, col_hi, 'o', 'LineWidth', 2.2, 'HandleVisibility', 'off');

    xlabel(ax1, '\Deltax (px)', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(ax1, '\Deltay (px)', 'FontSize', 10.5, 'FontWeight', 'bold');
    zlabel(ax1, '\Deltat (ms)', 'FontSize', 10.5, 'FontWeight', 'bold');
    xlim(ax1, [x_min, x_max]);
    ylim(ax1, [y_min, y_max]);
    zlim(ax1, [z_lo, z_hi]);
    title(ax1, sprintf('(a) 3D View  [GT = (%.1f, %.1f) px/s]', gt_v(1), gt_v(2)), ...
        'FontSize', 11.5, 'FontWeight', 'bold');
    az_deg = atan2d(b1, a1) - 65;
    view(ax1, [az_deg, 18]);
    legend(ax1, [h_pts, h_q, h_s1, h_s2, h_d1, h_d2], ...
        'Position', [0.04, 0.015, 0.34, 0.145], 'FontSize', 8.2, 'NumColumns', 1);

    %% Panel (b): Exact 2D Vertical Cross-Section Through Highlighted Event P_k
    % Slice plane passes through P_k = (dx_k, dy_k, dt_k) along unit vector u1 = (a1, b1)/||a1,b1||.
    % Parameter lambda (px) measures displacement from P_k along u1:
    %   x(lambda) = dx_k + lambda * u1(1),  y(lambda) = dy_k + lambda * u1(2)
    % In this exact slice:
    %   Plane 1 line: t_1(lambda) = t_pred1_ms(k) + g_norm * lambda
    %   Plane 2 line: t_2(lambda) = t_pred2_ms(k) + (a2*u1(1) + b2*u1(2)) * lambda
    %   Event P_k is at (lambda = 0, t = dt_ms(k)).
    %   Foot of perpendicular on Plane 1 is at (lambda_p, tp0) — EXACTLY on t_1(lambda)!
    %   Vertical drop to Plane 1 is (0, t_pred1_ms(k)) — EXACTLY on t_1(lambda)!
    %   Vertical drop to Plane 2 is (0, t_pred2_ms(k)) — EXACTLY on t_2(lambda)!
    ax2 = subplot('Position', [0.42, 0.23, 0.255, 0.65]);
    hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');

    u1 = [a1; b1] / g_norm;
    m2_slice = a2 * u1(1) + b2 * u1(2);

    t0   = dt_ms(i_hi);
    t1_0 = t_pred1_ms(i_hi);
    t2_0 = t_pred2_ms(i_hi);
    lam_p = (P_proj1(i_hi, 1) - dx(i_hi)) * u1(1) + (P_proj1(i_hi, 2) - dy(i_hi)) * u1(2);
    tp0   = P_proj1(i_hi, 3);

    % Check whether equal scale (1 px = 1 ms) can show the full triangle comfortably
    y_all = [t0, tp0, t1_0, t2_0];
    x_all = [0, lam_p];
    y_span = max(y_all) - min(y_all);
    x_span = max(x_all) - min(x_all);

    use_equal_scale = (y_span <= 14.0); % true for E-MOTION; very steep DVSFLOW16 uses readable aspect
    if use_equal_scale
        half_w = max([2.5, 0.68 * max(y_span, x_span)]);
        x_mid = 0.5 * (min(x_all) + max(x_all));
        y_mid = 0.5 * (min(y_all) + max(y_all));
        xl = [x_mid - half_w, x_mid + half_w];
        yl = [y_mid - half_w, y_mid + half_w];
    else
        x_pad = max(1.2, 0.55 * max(x_span, 1.0));
        y_pad = max(3.0, 0.16 * max(y_span, 1.0));
        xl = [min(x_all) - x_pad, max(x_all) + x_pad];
        yl = [min(y_all) - y_pad, max(y_all) + y_pad];
    end

    lam_line = linspace(xl(1) - 5, xl(2) + 5, 200);
    h_l1 = plot(ax2, lam_line, t1_0 + g_norm * lam_line, '-', 'Color', col_p1, 'LineWidth', 2.4, ...
        'DisplayName', sprintf('Plane 1 slice (slope = %.2f ms/px)', g_norm));
    h_l2 = plot(ax2, lam_line, t2_0 + m2_slice * lam_line, '--', 'Color', col_p2, 'LineWidth', 2.2, ...
        'DisplayName', sprintf('Plane 2 slice (slope = %.2f ms/px)', m2_slice));

    % Draw the exact right triangle for Plane 1 + vertical time residual to Plane 2
    % Slight horizontal visual offset ONLY if vertical segments overlap heavily -> draw t1 solid-dotted at x=0 and t2 dashed at x=0 with distinct width & endpoint markers
    h_perp = plot(ax2, [0, lam_p], [t0, tp0], '-', 'Color', col_p1, 'LineWidth', 2.6, ...
        'DisplayName', sprintf('Perpendicular d_\\perp = %.2f (to Plane 1)', orth_dists(i_hi)));
    h_vt1  = plot(ax2, [0, 0], [t0, t1_0], ':', 'Color', [0.15, 0.55, 0.85], 'LineWidth', 2.4, ...
        'DisplayName', sprintf('Time residual |\\delta t_1| = %.2f ms (to Plane 1)', time_res1_ms(i_hi)));
    h_vt2  = plot(ax2, [0, 0], [t0, t2_0], '--', 'Color', col_p2, 'LineWidth', 2.2, ...
        'DisplayName', sprintf('Time residual |\\delta t_2| = %.2f ms (to Plane 2)', time_res2_ms(i_hi)));

    % Draw exact 90-degree right-angle symbol when axis is equal
    if use_equal_scale && orth_dists(i_hi) > 0.15
        en = [0 - lam_p, t0 - tp0];
        en = en / norm(en);
        et = [1, g_norm] / hypot(1, g_norm);
        if dot([0 - lam_p, t1_0 - tp0], et) < 0, et = -et; end
        sz = min(0.32 * orth_dists(i_hi), 0.12 * (xl(2) - xl(1)));
        pA = [lam_p, tp0] + sz * en;
        pB = pA + sz * et;
        pC = [lam_p, tp0] + sz * et;
        plot(ax2, [pA(1), pB(1), pC(1)], [pA(2), pB(2), pC(2)], '-', 'Color', col_p1, 'LineWidth', 1.4, 'HandleVisibility', 'off');
    end

    % Endpoint markers (all lie EXACTLY on their respective lines!)
    h_pk = scatter(ax2, 0, t0, 95, col_hi, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.0, ...
        'DisplayName', sprintf('Highlighted event #%d', i_hi));
    scatter(ax2, lam_p, tp0, 48, col_p1, 'filled', 'HandleVisibility', 'off');
    scatter(ax2, 0, t1_0, 42, [0.15, 0.55, 0.85], '^', 'filled', 'HandleVisibility', 'off');
    scatter(ax2, 0, t2_0, 48, col_p2, 's', 'filled', 'HandleVisibility', 'off');

    % Clean direct annotations next to key points
    x_off = 0.04 * (xl(2) - xl(1));
    text(ax2, 0.5*lam_p, 0.5*(t0+tp0) + 0.06*(yl(2)-yl(1)), sprintf('d_\\perp=%.2f', orth_dists(i_hi)), ...
        'Color', col_p1, 'FontSize', 9, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
        'BackgroundColor', [1 1 1 0.85], 'Margin', 1);
    text(ax2, x_off, t2_0, sprintf('Plane 2: |\\delta t_2|=%.2f ms', time_res2_ms(i_hi)), ...
        'Color', col_p2, 'FontSize', 8.5, 'FontWeight', 'bold', 'VerticalAlignment', 'middle', ...
        'BackgroundColor', [1 1 1 0.85], 'Margin', 1);
    if abs(t1_0 - t2_0) > 0.08 * (yl(2) - yl(1))
        text(ax2, x_off, t1_0, sprintf('Plane 1: |\\delta t_1|=%.2f ms', time_res1_ms(i_hi)), ...
            'Color', [0.10, 0.45, 0.78], 'FontSize', 8.5, 'FontWeight', 'bold', 'VerticalAlignment', 'middle', ...
            'BackgroundColor', [1 1 1 0.85], 'Margin', 1);
    end

    if use_equal_scale
        axis(ax2, 'equal');
        scale_note = '1 px = 1 ms, True 90\circ';
    else
        scale_note = 'Stretched Axes (Steep Plane)';
    end
    xlim(ax2, xl);
    ylim(ax2, yl);
    xlabel(ax2, 'Offset along Plane-1 normal from Event #k (px)', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel(ax2, '\Deltat (ms)', 'FontSize', 10.5, 'FontWeight', 'bold');
    title(ax2, sprintf('(b) Exact Slice at Event #%d (%s)', i_hi, scale_note), ...
        'FontSize', 11, 'FontWeight', 'bold');
    legend(ax2, [h_pk, h_l1, h_l2, h_perp, h_vt1, h_vt2], ...
        'Position', [0.415, 0.015, 0.275, 0.145], 'FontSize', 8.0, 'NumColumns', 1);

    %% Panel (c): Direct Residual Comparison Across All 16 Events
    ax3 = subplot('Position', [0.725, 0.23, 0.255, 0.65]);
    hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');

    idx_ev = (1:n_pts)';
    b_bar = bar(ax3, idx_ev, [orth_dists, time_res2_ms], 'grouped', 'BarWidth', 0.85);
    b_bar(1).FaceColor = col_p1;
    b_bar(1).EdgeColor = 'none';
    b_bar(1).DisplayName = sprintf('Orthogonal d_\\perp to Plane 1 (RMS = %.2f)', fig_info.rms_orth_plane1);
    b_bar(2).FaceColor = col_p2;
    b_bar(2).EdgeColor = 'none';
    b_bar(2).DisplayName = sprintf('Time residual |\\delta t_2| to Plane 2 (RMS = %.2f ms)', fig_info.rms_time_plane2_ms);

    % Highlight event #i_hi on x-axis
    ymax_bar = max([orth_dists; time_res2_ms]) * 1.18;
    plot(ax3, [i_hi, i_hi], [0, ymax_bar], ':', 'Color', col_hi, 'LineWidth', 1.6, ...
        'DisplayName', sprintf('Highlighted Event #%d in (a),(b)', i_hi));

    xlim(ax3, [0.3, n_pts + 0.7]);
    ylim(ax3, [0, ymax_bar]);
    xticks(ax3, 1:n_pts);
    xlabel(ax3, 'Connected Neighbor Index (fit\_order 1..16)', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel(ax3, 'Residual Magnitude (1 ms = 1 px units)', 'FontSize', 10, 'FontWeight', 'bold');
    title(ax3, sprintf('(c) All 16 Residuals  [d_\\perp / |\\delta t_1| = cos\\theta = %.3f]', cos_theta), ...
        'FontSize', 11, 'FontWeight', 'bold');
    legend(ax3, 'Position', [0.72, 0.03, 0.265, 0.12], 'FontSize', 8.0, 'NumColumns', 1);

    sgtitle(fig, sprintf('Part 1 Task 2: Orthogonal Plane Fit vs. Timestamp-Error OLS (%s, Query %d)', ...
        dataset_name, query_id), 'FontSize', 13.5, 'FontWeight', 'bold');

    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    base_name = fullfile(out_dir, sprintf('task2_fitting_comparison_%s_q%d', ...
        regexprep(char(dataset_name), '[^A-Za-z0-9]', '_'), query_id));
    exportgraphics(fig, [base_name '.png'], 'Resolution', 300);
    exportgraphics(fig, [base_name '.pdf'], 'ContentType', 'image', 'Resolution', 300);
    savefig(fig, [base_name '.fig']);
    close(fig);
end

function poly = clip_plane_to_box(a, b, c, x_min, x_max, y_min, y_max, z_lo, z_hi)
% Compute clean convex polygon intersection of plane z = a*x + b*y + c with box
    % Start with the 4 corners of [x_min, x_max] x [y_min, y_max]
    corners = [x_min, y_min; x_max, y_min; x_max, y_max; x_min, y_max];
    pts = [corners, a * corners(:,1) + b * corners(:,2) + c];

    % Sutherland-Hodgman clip against z >= z_lo and z <= z_hi
    pts = clip_poly_z(pts, z_lo, +1);
    pts = clip_poly_z(pts, z_hi, -1);

    if size(pts, 1) < 3
        % Fallback to unclipped 4 corners if plane misses box (should not happen)
        poly = [corners, a * corners(:,1) + b * corners(:,2) + c];
    else
        poly = pts;
    end
end

function out = clip_poly_z(pts, z_lim, dir_sign)
% Keep vertices where dir_sign * (z - z_lim) >= 0
    n = size(pts, 1);
    if n == 0, out = pts; return; end
    out = zeros(0, 3);
    for i = 1:n
        p1 = pts(i, :);
        p2 = pts(mod(i, n) + 1, :);
        d1 = dir_sign * (p1(3) - z_lim);
        d2 = dir_sign * (p2(3) - z_lim);
        if d1 >= 0
            out(end+1, :) = p1; %#ok<AGROW>
            if d2 < 0
                t = d1 / (d1 - d2);
                out(end+1, :) = p1 + t * (p2 - p1); %#ok<AGROW>
            end
        elseif d2 >= 0
            t = d1 / (d1 - d2);
            out(end+1, :) = p1 + t * (p2 - p1); %#ok<AGROW>
        end
    end
end
