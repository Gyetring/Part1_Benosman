function fig_info = plot_task2_comparison(dx, dy, dt_us, gt_v, dataset_name, query_id, out_dir)
% PLOT_TASK2_COMPARISON Plot the 16 connected neighboring events with:
%   - Plane 1: Orthogonal distance least squares (1 ms = 1 px)
%   - Plane 2: Timestamp prediction error OLS (t = a*x + b*y + c)
%   - Orthogonal drop segments (perpendicular to Plane 1)
%   - Vertical time-axis residual segments (parallel to t-axis to Plane 2)
%
%   Three-panel publication-quality figure:
%     Panel A (Left)  : 3D spatio-temporal cloud (dx, dy, dt_ms) with both fitted planes,
%                       perpendicular drop segments to Plane 1, and vertical time-residual
%                       segments to Plane 2.
%     Panel B (Middle): 2D normal cross-section along Plane-1 gradient direction showing
%                       all 16 events and both residual types clearly without compression.
%     Panel C (Right) : Equal-scale (1 px = 1 ms) zoomed view around a highlighted event
%                       with an exact 90-degree right-angle symbol illustrating the
%                       geometric relationship d_perp = |delta_t_1| / sqrt(a^2 + b^2 + 1).

    dx = double(dx(:));
    dy = double(dy(:));
    dt_us = double(dt_us(:));
    dt_ms = dt_us / 1000.0;
    dt_s  = dt_us * 1e-6;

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
    t_pred2_ms = a2 * dx + b2 * dy + c2;
    time_res2_ms = abs(dt_ms - t_pred2_ms);

    t_pred1_ms = a1 * dx + b1 * dy + c1;
    time_res1_ms = abs(dt_ms - t_pred1_ms);

    fig_info = struct( ...
        'dataset', string(dataset_name), ...
        'query_id', query_id, ...
        'gt_v', gt_v, ...
        'v1', [vx1, vy1], ...
        'v2', [vx2, vy2], ...
        'a1_ms_px', a1, 'b1_ms_px', b1, 'c1_ms', c1, ...
        'a2_ms_px', a2, 'b2_ms_px', b2, 'c2_ms', c2, ...
        'slope1_norm', hypot(a1, b1), ...
        'slope2_norm', hypot(a2, b2), ...
        'orth_scale_factor', 1 / sqrt(a1^2 + b1^2 + 1), ...
        'rms_orth_plane1', sqrt(mean(orth_dists.^2)), ...
        'rms_time_plane1_ms', sqrt(mean(time_res1_ms.^2)), ...
        'rms_time_plane2_ms', sqrt(mean(time_res2_ms.^2)));

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80, 80, 1520, 560]);

    col_p1 = [0.00, 0.45, 0.74]; % blue (Plane 1: Orthogonal)
    col_p2 = [0.85, 0.33, 0.10]; % orange-red (Plane 2: OLS)
    col_pt = [0.15, 0.15, 0.15]; % charcoal events
    col_q  = [0.10, 0.65, 0.25]; % green query event
    col_hi = [0.65, 0.10, 0.65]; % purple highlight

    %% Panel A: 3D Spatio-Temporal Event Cloud & Both Fitted Planes
    ax1 = subplot('Position', [0.045, 0.23, 0.34, 0.65]);
    hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');

    x_grid = linspace(min(dx) - 0.5, max(dx) + 0.5, 16);
    y_grid = linspace(min(dy) - 0.5, max(dy) + 0.5, 16);
    [Xg, Yg] = meshgrid(x_grid, y_grid);
    Z1 = a1 * Xg + b1 * Yg + c1;
    Z2 = a2 * Xg + b2 * Yg + c2;

    t_pad = max(2.0, 0.20 * (max(dt_ms) - min(dt_ms)));
    z_lo = min([dt_ms; 0]) - t_pad;
    z_hi = max([dt_ms; 0]) + t_pad;
    Z1_plot = Z1; Z1_plot(Z1_plot < z_lo | Z1_plot > z_hi) = NaN;
    Z2_plot = Z2; Z2_plot(Z2_plot < z_lo | Z2_plot > z_hi) = NaN;

    h_s1 = surf(ax1, Xg, Yg, Z1_plot, 'FaceColor', col_p1, 'FaceAlpha', 0.22, ...
        'EdgeColor', col_p1, 'EdgeAlpha', 0.25, 'DisplayName', ...
        sprintf('Plane 1 (Orthogonal, 1 ms = 1 px): v = (%.1f, %.1f)', vx1, vy1));
    h_s2 = surf(ax1, Xg, Yg, Z2_plot, 'FaceColor', col_p2, 'FaceAlpha', 0.20, ...
        'EdgeColor', col_p2, 'EdgeAlpha', 0.25, 'DisplayName', ...
        sprintf('Plane 2 (OLS time error): v = (%.1f, %.1f)', vx2, vy2));

    h_d1 = gobjects(1);
    for i = 1:numel(dx)
        hl = plot3(ax1, [dx(i), P_proj1(i,1)], [dy(i), P_proj1(i,2)], [dt_ms(i), P_proj1(i,3)], ...
            '-', 'Color', col_p1, 'LineWidth', 1.4);
        if i == 1
            h_d1 = hl;
            set(h_d1, 'DisplayName', 'Orthogonal drop to Plane 1 (perpendicular)');
        else
            set(hl, 'HandleVisibility', 'off');
        end
    end
    scatter3(ax1, P_proj1(:,1), P_proj1(:,2), P_proj1(:,3), 16, col_p1, 'filled', 'HandleVisibility', 'off');

    h_d2 = gobjects(1);
    for i = 1:numel(dx)
        hl = plot3(ax1, [dx(i), dx(i)], [dy(i), dy(i)], [dt_ms(i), t_pred2_ms(i)], ...
            '--', 'Color', col_p2, 'LineWidth', 1.4);
        if i == 1
            h_d2 = hl;
            set(h_d2, 'DisplayName', 'Time residual to Plane 2 (along \Deltat-axis)');
        else
            set(hl, 'HandleVisibility', 'off');
        end
    end
    scatter3(ax1, dx, dy, t_pred2_ms, 16, col_p2, 's', 'filled', 'HandleVisibility', 'off');

    h_pts = scatter3(ax1, dx, dy, dt_ms, 48, col_pt, 'filled', ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.6, 'DisplayName', '16 connected neighbors');
    h_q = scatter3(ax1, 0, 0, 0, 88, col_q, 'p', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.7, 'DisplayName', 'Query event (0, 0, 0)');

    xlabel(ax1, '\Deltax (px)', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(ax1, '\Deltay (px)', 'FontSize', 10.5, 'FontWeight', 'bold');
    zlabel(ax1, '\Deltat (ms)', 'FontSize', 10.5, 'FontWeight', 'bold');
    zlim(ax1, [z_lo, z_hi]);
    title(ax1, sprintf('(a) 3D View  [GT = (%.1f, %.1f) px/s]', gt_v(1), gt_v(2)), ...
        'FontSize', 11.5, 'FontWeight', 'bold');
    az_deg = atan2d(b1, a1) - 65;
    view(ax1, [az_deg, 18]);
    legend(ax1, [h_pts, h_q, h_s1, h_s2, h_d1, h_d2], 'Position', [0.05, 0.02, 0.34, 0.14], 'FontSize', 8.2, 'NumColumns', 1);

    %% Panel B: 2D Full Normal Cross-Section (Readable Aspect)
    ax2 = subplot('Position', [0.435, 0.23, 0.25, 0.65]);
    hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');

    g_norm = hypot(a1, b1);
    u = [a1; b1] / g_norm;
    s_coord = dx * u(1) + dy * u(2);
    s_proj1 = P_proj1(:,1) * u(1) + P_proj1(:,2) * u(2);

    v_perp = [-u(2); u(1)];
    w_coord = dx * v_perp(1) + dy * v_perp(2);
    m2_u = a2 * u(1) + b2 * u(2);
    m2_w = a2 * v_perp(1) + b2 * v_perp(2);

    s_line = linspace(min(s_coord) - 0.8, max(s_coord) + 0.8, 100);
    t_line1 = g_norm * s_line + c1;
    t_line2 = m2_u * s_line + m2_w * mean(w_coord) + c2;

    hl1 = plot(ax2, s_line, t_line1, '-', 'Color', col_p1, 'LineWidth', 2.2, ...
        'DisplayName', sprintf('Plane 1 (slope %.2f ms/px, RMS d_\\perp = %.2f)', g_norm, fig_info.rms_orth_plane1));
    hl2 = plot(ax2, s_line, t_line2, '-', 'Color', col_p2, 'LineWidth', 2.2, ...
        'DisplayName', sprintf('Plane 2 (slope %.2f ms/px, RMS |\\delta t| = %.2f ms)', m2_u, fig_info.rms_time_plane2_ms));

    hd1 = gobjects(1);
    for i = 1:numel(dx)
        hl = plot(ax2, [s_coord(i), s_proj1(i)], [dt_ms(i), P_proj1(i,3)], ...
            '-', 'Color', col_p1, 'LineWidth', 1.4);
        if i == 1
            hd1 = hl;
            set(hd1, 'DisplayName', 'Orthogonal drop to Plane 1 (d_\perp)');
        else
            set(hl, 'HandleVisibility', 'off');
        end
    end

    hd2 = gobjects(1);
    for i = 1:numel(dx)
        hl = plot(ax2, [s_coord(i), s_coord(i)], [dt_ms(i), t_pred2_ms(i)], ...
            '--', 'Color', col_p2, 'LineWidth', 1.4);
        if i == 1
            hd2 = hl;
            set(hd2, 'DisplayName', 'Vertical time residual to Plane 2 (|\Delta t - \Delta t_{pred}|)');
        else
            set(hl, 'HandleVisibility', 'off');
        end
    end

    % Pick the event with largest orthogonal distance to highlight in Panel C
    [~, i_hi] = max(orth_dists);

    hp2 = scatter(ax2, s_coord, dt_ms, 46, col_pt, 'filled', ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.6, 'DisplayName', '16 connected neighbors');
    hq2 = scatter(ax2, 0, 0, 86, col_q, 'p', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.7, 'DisplayName', 'Query event (0, 0)');
    scatter(ax2, s_coord(i_hi), dt_ms(i_hi), 95, col_hi, 'o', 'LineWidth', 2.0, 'HandleVisibility', 'off');

    xlim(ax2, [min(s_coord) - 0.8, max(s_coord) + 0.8]);
    ylim(ax2, [z_lo, z_hi]);
    xlabel(ax2, 'Normal-axis coordinate s (px)', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(ax2, '\Deltat (ms)', 'FontSize', 10.5, 'FontWeight', 'bold');
    title(ax2, '(b) 2D Normal Cross-Section (Full Range)', 'FontSize', 11.5, 'FontWeight', 'bold');
    legend(ax2, [hl1, hl2, hd1, hd2, hp2, hq2], 'Position', [0.43, 0.02, 0.27, 0.14], 'FontSize', 8.0, 'NumColumns', 1);

    %% Panel C: Equal-Scale (1 px = 1 ms) Zoomed Geometry Around Highlighted Event
    ax3 = subplot('Position', [0.735, 0.23, 0.24, 0.65]);
    hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');

    s0 = s_coord(i_hi);
    t0 = dt_ms(i_hi);
    sp0 = s_proj1(i_hi);
    tp0 = P_proj1(i_hi, 3);
    t_p1_vert = t_pred1_ms(i_hi);
    t_p2_vert = t_pred2_ms(i_hi);

    % Choose a clean square window centered between event and projections
    half_win = max([2.2, 1.35 * orth_dists(i_hi), 0.65 * abs(t0 - t_p2_vert)]);
    half_win = min(half_win, 10.0);
    s_mid = 0.5 * (s0 + sp0);
    t_mid = 0.5 * (t0 + tp0);

    s_z = linspace(s_mid - 1.5*half_win, s_mid + 1.5*half_win, 100);
    plot(ax3, s_z, g_norm * s_z + c1, '-', 'Color', col_p1, 'LineWidth', 2.4, ...
        'DisplayName', 'Plane 1 (orthogonal fit)');
    % Plane 2 line evaluated at the highlighted event's transverse offset w_coord(i_hi)
    plot(ax3, s_z, m2_u * s_z + m2_w * w_coord(i_hi) + c2, '-', 'Color', col_p2, 'LineWidth', 2.4, ...
        'DisplayName', 'Plane 2 (OLS fit)');

    % Plot orthogonal segment to Plane 1
    h_z1 = plot(ax3, [s0, sp0], [t0, tp0], '-', 'Color', col_p1, 'LineWidth', 2.2, ...
        'DisplayName', sprintf('d_\\perp = %.2f (90\\circ to Plane 1)', orth_dists(i_hi)));
    % Plot vertical time difference to Plane 1 (dotted blue) and Plane 2 (dashed orange)
    h_z1t = plot(ax3, [s0, s0], [t0, t_p1_vert], ':', 'Color', [0.2 0.55 0.85], 'LineWidth', 1.8, ...
        'DisplayName', sprintf('|\\delta t_1| = %.2f ms (to Plane 1)', time_res1_ms(i_hi)));
    h_z2 = plot(ax3, [s0, s0], [t0, t_p2_vert], '--', 'Color', col_p2, 'LineWidth', 2.2, ...
        'DisplayName', sprintf('|\\delta t_2| = %.2f ms (to Plane 2)', time_res2_ms(i_hi)));

    % Draw exact 90-degree right-angle marker at foot of perpendicular (sp0, tp0)
    vec_n = [s0 - sp0, t0 - tp0];
    if norm(vec_n) > 1e-6
        en = vec_n / norm(vec_n);
        et = [1, g_norm] / hypot(1, g_norm);
        if dot([0, t_p1_vert - tp0], et) < 0
            et = -et;
        end
        sz = 0.14 * half_win;
        pA = [sp0, tp0] + sz * en;
        pB = pA + sz * et;
        pC = [sp0, tp0] + sz * et;
        plot(ax3, [pA(1), pB(1), pC(1)], [pA(2), pB(2), pC(2)], '-', 'Color', col_p1, 'LineWidth', 1.4, 'HandleVisibility', 'off');
    end

    % Plot events in zoom window
    scatter(ax3, s_coord, dt_ms, 52, col_pt, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.6, 'HandleVisibility', 'off');
    scatter(ax3, s0, t0, 100, col_hi, 'o', 'LineWidth', 2.2, 'DisplayName', sprintf('Highlighted event #%d', i_hi));
    scatter(ax3, sp0, tp0, 36, col_p1, 'filled', 'HandleVisibility', 'off');
    scatter(ax3, s0, t_p2_vert, 36, col_p2, 's', 'filled', 'HandleVisibility', 'off');

    axis(ax3, 'equal');
    xlim(ax3, [s_mid - half_win, s_mid + half_win]);
    ylim(ax3, [t_mid - half_win, t_mid + half_win]);
    xlabel(ax3, 'Normal-axis s (px)  [1 px = 1 ms]', 'FontSize', 10.5, 'FontWeight', 'bold');
    ylabel(ax3, '\Deltat (ms)  [equal scale]', 'FontSize', 10.5, 'FontWeight', 'bold');
    title(ax3, sprintf('(c) Equal-Scale Detail (cos\\theta = %.3f)', fig_info.orth_scale_factor), ...
        'FontSize', 11.5, 'FontWeight', 'bold');
    legend(ax3, [h_z1, h_z1t, h_z2], 'Position', [0.735, 0.03, 0.24, 0.12], 'FontSize', 8.2, 'NumColumns', 1);

    sgtitle(fig, sprintf('Part 1 Task 2: Orthogonal Distance vs. Timestamp-Error OLS (%s, Query %d)', ...
        dataset_name, query_id), 'FontSize', 13.5, 'FontWeight', 'bold');

    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    base_name = fullfile(out_dir, sprintf('task2_fitting_comparison_%s_q%d', ...
        regexprep(char(dataset_name), '[^A-Za-z0-9]', '_'), query_id));
    exportgraphics(fig, [base_name '.png'], 'Resolution', 300);
    exportgraphics(fig, [base_name '.pdf'], 'ContentType', 'image', 'Resolution', 300);
    savefig(fig, [base_name '.fig']);
    close(fig);
end
