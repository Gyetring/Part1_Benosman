function [tbl_results, tbl_tuning] = run_task1_benosman(datasets, part2_test_nb, fixed_th_dist, fixed_th_conv)
% RUN_TASK1_BENOSMAN Run Part 1 Task 1:
%   (a) Distance-threshold calibration & diagnostics on E-MOTION test_27
%   (b) Paper config (3x3 px, +-1 ms, 1 ms = 1 px, iterative outlier rejection)
%   (c) Control config (5x5 px, +-5 ms, 1 ms = 1 px, keep all neighbors)
%   Both evaluated on test_27 (27 queries) and evaluation_378 (210 + 168 queries).

    %% 1. Threshold tuning table on E-MOTION test_27 (strictly development_mask only)
    em = datasets.EMOTION;
    dev_idx = find(em.queries.development_mask);
    ths = [0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 1.00, 1.50, 2.00, Inf];

    tune_rows = {};
    for t_i = 1:numel(ths)
        th = ths(t_i);
        % (i) 3x3 +-1ms literal paper config
        cfg3 = make_cfg(1, 1000, true, th, fixed_th_conv, 6);
        errs3 = [];
        for k = 1:numel(dev_idx)
            qi = dev_idx(k);
            c = em.clips{double(em.queries.clip_index_zero_based(qi)) + 1};
            [vx, vy] = benosman_estimate(c, double(em.queries.xy(qi,1)), double(em.queries.xy(qi,2)), ...
                double(em.queries.t_us(qi)), double(em.queries.polarity(qi)), cfg3);
            if isfinite(vx) && isfinite(vy)
                gt = em.queries.velocity_normal_px_s(qi, :);
                errs3(end+1) = hypot(vx - gt(1), vy - gt(2)); %#ok<AGROW>
            end
        end

        % (ii) Diagnostic: 5x5 +-5ms with iterative rejection on test_27
        cfg5 = make_cfg(2, 5000, true, th, fixed_th_conv, 6);
        errs5 = []; kept5 = [];
        for k = 1:numel(dev_idx)
            qi = dev_idx(k);
            c = em.clips{double(em.queries.clip_index_zero_based(qi)) + 1};
            [vx, vy, ~, ~, meta] = benosman_estimate(c, double(em.queries.xy(qi,1)), double(em.queries.xy(qi,2)), ...
                double(em.queries.t_us(qi)), double(em.queries.polarity(qi)), cfg5);
            if isfinite(vx) && isfinite(vy)
                gt = em.queries.velocity_normal_px_s(qi, :);
                errs5(end+1) = hypot(vx - gt(1), vy - gt(2)); %#ok<AGROW>
                kept5(end+1) = meta.n_final_events; %#ok<AGROW>
            end
        end

        % (iii) Diagnostic: Part 2 16-neighbors on test_27 with iterative rejection
        qids_16 = unique(part2_test_nb.query_id(part2_test_nb.dataset == "E-MOTION"));
        errs16 = []; kept16 = [];
        for k = 1:numel(qids_16)
            qid = qids_16(k);
            qi = qid + 1;
            sub = sortrows(part2_test_nb(part2_test_nb.dataset == "E-MOTION" & part2_test_nb.query_id == qid, :), 'fit_order');
            P = [double(sub.dx_px), double(sub.dy_px), double(sub.dt_us) / 1000.0];
            [vx, vy, ok, n_kept] = iter_orth_on_points(P, th, fixed_th_conv, 6);
            if ok
                gt = em.queries.velocity_normal_px_s(qi, :);
                errs16(end+1) = hypot(vx - gt(1), vy - gt(2)); %#ok<AGROW>
                kept16(end+1) = n_kept; %#ok<AGROW>
            end
        end

        tune_rows(end+1, :) = { ... %#ok<AGROW>
            th, ...
            numel(errs3), numel(dev_idx), safe_median(errs3), ...
            numel(errs5), numel(dev_idx), safe_median(errs5), safe_mean(errs5), safe_median(kept5), ...
            numel(errs16), numel(qids_16), safe_median(errs16), safe_mean(errs16), safe_median(kept16) ...
        };
    end

    tbl_tuning = cell2table(tune_rows, 'VariableNames', { ...
        'th_dist', ...
        'valid_3x3_1ms', 'total_3x3_1ms', 'med_err_3x3_1ms', ...
        'valid_5x5_5ms_diag', 'total_5x5_5ms_diag', 'med_err_5x5_5ms_diag', 'mean_err_5x5_5ms_diag', 'med_kept_5x5_5ms', ...
        'valid_16nb_diag', 'total_16nb_diag', 'med_err_16nb_diag', 'mean_err_16nb_diag', 'med_kept_16nb'});

    %% 2. Run fixed configs on test_27 and evaluation_378
    cfg_paper   = make_cfg(1, 1000, true,  fixed_th_dist, fixed_th_conv, 6);
    cfg_control = make_cfg(2, 5000, false, Inf,           fixed_th_conv, 6);

    splits = { ...
        struct('split', "test_27",        'dataset', "E-MOTION",  'S', datasets.EMOTION,   'idxs', find(datasets.EMOTION.queries.development_mask)), ...
        struct('split', "evaluation_378", 'dataset', "E-MOTION",  'S', datasets.EMOTION,   'idxs', find(datasets.EMOTION.queries.evaluation_mask)), ...
        struct('split', "evaluation_378", 'dataset', "DVSFLOW16", 'S', datasets.DVSFLOW16, 'idxs', find(datasets.DVSFLOW16.queries.evaluation_mask)) ...
    };

    configs = { ...
        struct('name', "task1_benosman_3x3_1ms_iter", 'cfg', cfg_paper), ...
        struct('name', "task1_benosman_5x5_5ms_all",  'cfg', cfg_control) ...
    };

    % Warm-up JIT before timing
    c0 = em.clips{1};
    benosman_estimate(c0, double(em.queries.xy(1,1)), double(em.queries.xy(1,2)), ...
        double(em.queries.t_us(1)), double(em.queries.polarity(1)), cfg_paper);
    benosman_estimate(c0, double(em.queries.xy(1,1)), double(em.queries.xy(1,2)), ...
        double(em.queries.t_us(1)), double(em.queries.polarity(1)), cfg_control);

    rows = {};
    for ci = 1:numel(configs)
        cname = configs{ci}.name;
        cfg = configs{ci}.cfg;
        for si = 1:numel(splits)
            sp = splits{si};
            S = sp.S;
            idxs = sp.idxs;
            for k = 1:numel(idxs)
                qi = idxs(k);
                qid = qi - 1;
                c = S.clips{double(S.queries.clip_index_zero_based(qi)) + 1};
                xq = double(S.queries.xy(qi, 1));
                yq = double(S.queries.xy(qi, 2));
                tq = double(S.queries.t_us(qi));
                pq = double(S.queries.polarity(qi));
                [vx, vy, elapsed_ms, reason, meta] = benosman_estimate(c, xq, yq, tq, pq, cfg);
                rows(end+1, :) = { ... %#ok<AGROW>
                    sp.split, sp.dataset, cname, qid, vx, vy, elapsed_ms, reason, ...
                    meta.n_initial_events, meta.n_initial_unique_pixels, ...
                    meta.n_final_events, meta.n_final_unique_pixels, meta.n_iterations ...
                };
            end
        end
    end

    tbl_results = cell2table(rows, 'VariableNames', { ...
        'split', 'dataset', 'setting', 'query_id', 'vx_px_s', 'vy_px_s', 'elapsed_ms', 'invalid_reason', ...
        'n_initial_events', 'n_initial_unique_pixels', 'n_final_events', 'n_final_unique_pixels', 'n_iterations'});
end

function cfg = make_cfg(r_xy, dt_us, do_iter, th_dist, th_conv, min_u)
    cfg = struct( ...
        'r_xy', r_xy, ...
        'dt_us', dt_us, ...
        'sec_per_t_unit', 1e-3, ...
        'do_iterative', do_iter, ...
        'th_dist', th_dist, ...
        'th_conv', th_conv, ...
        'max_iter', 100, ...
        'min_unique_pixels', min_u);
end

function [vx, vy, ok, n_kept] = iter_orth_on_points(P, th, th_conv, min_u)
    vx = NaN; vy = NaN; ok = false; n_kept = size(P,1);
    [pi_v, valid] = fit_plane_orthogonal(P);
    if ~valid, return; end
    if isfinite(th)
        for it = 1:100
            d = abs(P * pi_v(1:3) + pi_v(4));
            keep = d <= th;
            if all(keep), break; end
            if sum(keep) < 3, return; end
            P = P(keep, :);
            [pi_new, valid] = fit_plane_orthogonal(P);
            if ~valid, return; end
            if dot(pi_new(1:3), pi_v(1:3)) < 0, pi_new = -pi_new; end
            diff_n = norm(pi_new - pi_v);
            pi_v = pi_new;
            if diff_n <= th_conv, break; end
        end
    end
    n_kept = size(P,1);
    if size(unique(P(:,1:2),'rows'), 1) < min_u, return; end
    [vx, vy, ok] = plane_to_normal_flow(pi_v, 1e-3, 1.0);
end

function m = safe_median(v)
    if isempty(v), m = NaN; else, m = median(v); end
end

function m = safe_mean(v)
    if isempty(v), m = NaN; else, m = mean(v); end
end
