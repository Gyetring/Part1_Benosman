%% CS270 Custom Project - Part 1 (Ryad Benosman Method)
% Run script to reproduce all Part 1 experiments, CSV deliverables, and figures.
%
% Usage:
%   1. Ensure the MAT data folder and Part 2 handoff folder exist at the paths below
%   2. Run `run_part1_all` in MATLAB.
%   3. All CSV outputs are written to `./results/` and figures to `./figures/`.

clear; clc;

%% 0. Path Configuration (auto-detects workspace folders; override if needed)

%  Note: Ensure that the directories are correctly structured.
%  |-- CS270_MAT数据_378点.
%  |-- CS_270_Part2数据给Part1_选点结果与样例 (Part 2 handoff CSVs)
%  |-- Part1_Benosman (this script and related functions)

script_dir = fileparts(mfilename('fullpath'));  % Part1_Benosman directory
proj_root  = fileparts(script_dir);             % The parent directory of Part1_Benosman (project directory)
addpath(fullfile(script_dir, 'lib'));           % Add all functions in Part1_Benosman/lib to the path

% Locate MAT data directory and Part 2 handoff directory
mat_dir   = find_matching_dir(proj_root, 'CS270_MAT*');     % i.e. CS_270_MAT数据_378点.
part2_dir = find_matching_dir(proj_root, 'CS270_Part2*');   % i.e. CS_270_Part2数据给Part1_选点结果与样例

% Resolve raw mat dataset
em_mat_path = fullfile(mat_dir, 'E-MOTION',  'COMMON_E_MOTION.mat');    % Path to E-MOTION dataset MAT file
dv_mat_path = fullfile(mat_dir, 'DVSFLOW16', 'COMMON_DVSFLOW16.mat');   % Path to DVSFLOW16 dataset MAT file

% Resolve Part 2 selected point paths
p2_test_status_path = fullfile(part2_dir, 'test_27',        'selection_status.csv');    
p2_test_nb_path     = fullfile(part2_dir, 'test_27',        'neighbors.csv');
p2_eval_status_path = fullfile(part2_dir, 'evaluation_378', 'selection_status.csv');
p2_eval_nb_path     = fullfile(part2_dir, 'evaluation_378', 'neighbors.csv');

% Output directories for results and figures
out_res_dir = fullfile(script_dir, 'results');
out_fig_dir = fullfile(script_dir, 'figures');
if ~exist(out_res_dir, 'dir'), mkdir(out_res_dir); end
if ~exist(out_fig_dir, 'dir'), mkdir(out_fig_dir); end

%% 1. Fixed Parameters
FIXED_TH_DIST = 1.0;   % Orthogonal distance threshold in scaled (1 px = 1 ms) units
FIXED_TH_CONV = 1e-5;  % Convergence threshold ||pi_k - pi_{k-1}||_2 (Benosman Alg. 1)

% Log configuration and fixed parameters
fprintf('=== CS270 Part 1 (Benosman Method) ===\n');
fprintf('MATLAB version : %s\n', version);
fprintf('MAT directory  : %s\n', mat_dir);
fprintf('Part2 directory: %s\n', part2_dir);
fprintf('Fixed params   : th_dist = %.4g (at 1 ms = 1 px), th_conv = %.1e, min_unique_px = 6\n\n', ...
    FIXED_TH_DIST, FIXED_TH_CONV);

%% 2. Load Datasets & Part 2 Selections (timed separately as required by Part 3)
% Load datasets and Part 2 selections with timing
t_load_em = tic;                        % Start a stopwatch timer for E-MOTION dataset loading
datasets.EMOTION = load(em_mat_path);
load_em_ms = toc(t_load_em) * 1e3;      % Elapsed time in milliseconds for E-MOTION dataset loading

% Similarly, start a stopwatch timer for DVSFLOW16 dataset loading
t_load_dv = tic;
datasets.DVSFLOW16 = load(dv_mat_path);
load_dv_ms = toc(t_load_dv) * 1e3;      

% Load Part 2 selections with timing
t_load_p2 = tic;
p2_test_st = readtable(p2_test_status_path, 'TextType', 'string');
p2_test_nb = readtable(p2_test_nb_path,     'TextType', 'string');
p2_eval_st = readtable(p2_eval_status_path, 'TextType', 'string');
p2_eval_nb = readtable(p2_eval_nb_path,     'TextType', 'string');
load_p2_ms = toc(t_load_p2) * 1e3;
% Note: the csv file structure: dataset,query_id,fit_order,dx_px,dy_px,dt_us for neighbors.csv

fprintf('File loading times: E-MOTION = %.1f ms, DVSFLOW16 = %.1f ms, Part 2 CSVs = %.1f ms\n\n', ...
    load_em_ms, load_dv_ms, load_p2_ms);

% To make it easier to write uniform format of for loop, we create this structure:
% part2_splits{1}
%     split = "test_27"
%     status_tbl = test_27/selection_status.csv
%     neighbors_tbl = test_27/neighbors.csv
% part2_splits{2}
%     split = "evaluation_378"
%     status_tbl = evaluation_378/selection_status.csv
%     neighbors_tbl = evaluation_378/neighbors.csv
% then:
% for si = 1:numel(part2_splits)
%     sp = part2_splits{si};
% split_name = sp.split;
% st = sp.status_tbl;
% nb = sp.neighbors_tbl;
part2_splits = { ...
    struct('split', "test_27",        'status_tbl', p2_test_st, 'neighbors_tbl', p2_test_nb), ...
    struct('split', "evaluation_378", 'status_tbl', p2_eval_st, 'neighbors_tbl', p2_eval_nb) ...
};

% Record timing overhead (file load) and clip query time-window metadata
tbl_io_timing = table( ...
    ["load_COMMON_E_MOTION.mat"; "load_COMMON_DVSFLOW16.mat"; "load_Part2_CSVs"], ...
    [load_em_ms; load_dv_ms; load_p2_ms], ...
    'VariableNames', {'operation', 'elapsed_ms'});
writetable(tbl_io_timing, fullfile(out_res_dir, 'io_loading_times.csv'));


% We'll be mainly using structures datasets.EMOTION.queries and datasets.EMOTION.clips
% queries usage example:
% i = qid + 1;
% To get events:
% xq = queries.xy(i, 1);
% yq = queries.xy(i, 2);
% tq = queries.t_us(i);
% pq = queries.polarity(i);
% To get ground truth:
% [gt_vx, gt_vy] = queries.velocity_normal_px_s(i);
% To get masks:
% queries.development_mask queries.evaluation_mask
% and then: dev_idx = find(em.queries.development_mask); to get the indices of development queries
% To know which clip this query belongs to:
% queries.clip_index_zero_based gives the zero-based index of the clip this query belongs to
% so we use c = clips{double(clip_index_zero_based(qi)) + 1}; 

% clips usage example:
% c = datasets.EMOTION.clips{1};
% and we mainly use c.x, c.y, c.t_us, and c.polarity
% in task 1: we use clip.t_us to find time windows, and filter out corresponding x, y, polarity

% after all that, the memory layout is like this:
% datasets.EMOTION.queries
% datasets.EMOTION.clips
% datasets.DVSFLOW16.queries
% datasets.DVSFLOW16.clips
% part2_splits
%   ├── test_27
%   │   ├── selection_status
%   │   └── neighbors
%   └── evaluation_378
%       ├── selection_status
%       └── neighbors
% datasets: give raw events for task1(to select neigbors itself) and its ground truth
% part2_splits: give task2 & task3 the 16 neighbors they must use


% ================= algorithm execution begin =================
%% 3. Run Task 1: Benosman Paper Config (3x3, +-1 ms, iter) vs Control (5x5, +-5 ms, all)
% Task 1 needs to select neighbors for each query based on the specified thresholds
fprintf('--- Running Task 1 (Threshold calibration on test_27 + Paper vs Control) ---\n');
[t1_res, t1_tune] = run_task1_benosman(datasets, p2_test_nb, FIXED_TH_DIST, FIXED_TH_CONV);
writetable(t1_tune, fullfile(out_res_dir, 'task1_tuning_test27.csv'));

%% 4. Run Task 2: Compare 3 Fitting Methods on Part 2's 16 Connected Neighbors
fprintf('--- Running Task 2 (3 Fitting Methods on 16 Connected Neighbors) ---\n');
[t2_res, t2_pair] = run_task2_fitting_comparison(datasets, part2_splits);

%% 5. Run Task 3: Time Units, Coordinate Origin, and Space-Time Scaling
fprintf('--- Running Task 3 (Time Units, Coordinate Origin, Space-Time Scale) ---\n');
[t3_res, t3_diag] = run_task3_units_origin_scale(datasets, part2_splits);
% ================= algorithm execution end =================

%% 6. Save Standardized Per-Query CSV Results (Split into test_27 and evaluation_378)
std_cols = {'dataset', 'setting', 'query_id', 'vx_px_s', 'vy_px_s', 'elapsed_ms', 'invalid_reason'};

% Task 1 CSVs (both standard schema and extended diagnostics with neighbor counts)
writetable(t1_res(t1_res.split == "test_27", std_cols),        fullfile(out_res_dir, 'results_test27_task1.csv'));
writetable(t1_res(t1_res.split == "evaluation_378", std_cols), fullfile(out_res_dir, 'results_eval378_task1.csv'));
writetable(t1_res,                                             fullfile(out_res_dir, 'task1_detailed_counts_all.csv'));

% Task 2 CSVs
writetable(t2_res(t2_res.split == "test_27", std_cols),        fullfile(out_res_dir, 'results_test27_task2.csv'));
writetable(t2_res(t2_res.split == "evaluation_378", std_cols), fullfile(out_res_dir, 'results_eval378_task2.csv'));
writetable(t2_pair(t2_pair.split == "test_27", :),             fullfile(out_res_dir, 'task2_pairwise_diff_test27.csv'));
writetable(t2_pair(t2_pair.split == "evaluation_378", :),      fullfile(out_res_dir, 'task2_pairwise_diff_eval378.csv'));

% Task 3 CSVs
writetable(t3_res(t3_res.split == "test_27", std_cols),        fullfile(out_res_dir, 'results_test27_task3.csv'));
writetable(t3_res(t3_res.split == "evaluation_378", std_cols), fullfile(out_res_dir, 'results_eval378_task3.csv'));
writetable(t3_diag(t3_diag.split == "test_27", :),             fullfile(out_res_dir, 'task3_diagnostics_test27.csv'));
writetable(t3_diag(t3_diag.split == "evaluation_378", :),      fullfile(out_res_dir, 'task3_diagnostics_eval378.csv'));

% Combined master CSVs for Part 3 convenience
all_test27 = [ ...
    t1_res(t1_res.split == "test_27", std_cols); ...
    t2_res(t2_res.split == "test_27", std_cols); ...
    t3_res(t3_res.split == "test_27", std_cols) ...
];
all_eval378 = [ ...
    t1_res(t1_res.split == "evaluation_378", std_cols); ...
    t2_res(t2_res.split == "evaluation_378", std_cols); ...
    t3_res(t3_res.split == "evaluation_378", std_cols) ...
];
writetable(all_test27,  fullfile(out_res_dir, 'results_test27_all.csv'));
writetable(all_eval378, fullfile(out_res_dir, 'results_eval378_all.csv'));

%% 7. Compute and Print Summary Metrics Table
fprintf('\n=== Summary Metrics (Valid Coverage, Median GT Vector Error, Median Runtime) ===\n');
tbl_summary = build_summary_table([t1_res(:, ['split', std_cols]); t2_res; t3_res], datasets);
writetable(tbl_summary, fullfile(out_res_dir, 'summary_metrics.csv'));
disp(tbl_summary);

fprintf('\n=== Task 2 Pairwise Velocity Differences (Jointly Valid Queries) ===\n');
print_task2_pairwise_summary(t2_pair);

fprintf('\n=== Task 3 Units, Origin & Scale Verification Summary ===\n');
print_task3_summary(t3_diag);

%% 8. Generate Required Task 2 Comparison Figures
% Generate for E-MOTION test query 0 (matches Part 2's example_E_MOTION_0.csv)
% and also for a clear evaluation query on E-MOTION and DVSFLOW16!
fprintf('\n--- Generating Task 2 Figures ---\n');
fig_examples = { ...
    struct('split', "test_27",        'nb', p2_test_nb, 'ds', "E-MOTION",  'qid', 0), ...
    struct('split', "evaluation_378", 'nb', p2_eval_nb, 'ds', "E-MOTION",  'qid', 150), ...
    struct('split', "evaluation_378", 'nb', p2_eval_nb, 'ds', "DVSFLOW16", 'qid', 81) ...
};
fig_summary_rows = {};
for fi = 1:numel(fig_examples)
    ex = fig_examples{fi};
    sub = ex.nb(ex.nb.dataset == ex.ds & ex.nb.query_id == ex.qid, :);
    if height(sub) ~= 16
        % Fallback to first available 16-neighbor query in this dataset
        avail = unique(ex.nb.query_id(ex.nb.dataset == ex.ds));
        ex.qid = avail(1);
        sub = ex.nb(ex.nb.dataset == ex.ds & ex.nb.query_id == ex.qid, :);
    end
    sub = sortrows(sub, 'fit_order');
    if ex.ds == "E-MOTION"
        gt = datasets.EMOTION.queries.velocity_normal_px_s(ex.qid + 1, :);
    else
        gt = datasets.DVSFLOW16.queries.velocity_normal_px_s(ex.qid + 1, :);
    end
    finfo = plot_task2_comparison(sub.dx_px, sub.dy_px, sub.dt_us, gt, ex.ds, ex.qid, out_fig_dir);
    fprintf('  Saved figure for %s query %d: v1=(%.1f, %.1f), v2=(%.1f, %.1f), GT=(%.1f, %.1f), cos_theta=%.3f\n', ...
        finfo.dataset, finfo.query_id, finfo.v1(1), finfo.v1(2), finfo.v2(1), finfo.v2(2), ...
        finfo.gt_v(1), finfo.gt_v(2), finfo.orth_scale_factor);
    fig_summary_rows(end+1, :) = {finfo.dataset, finfo.query_id, ... %#ok<AGROW>
        finfo.gt_v(1), finfo.gt_v(2), finfo.v1(1), finfo.v1(2), finfo.v2(1), finfo.v2(2), ...
        finfo.slope1_norm, finfo.slope2_norm, finfo.orth_scale_factor, ...
        finfo.rms_orth_plane1, finfo.rms_time_plane1_ms, finfo.rms_time_plane2_ms};
end
tbl_fig_info = cell2table(fig_summary_rows, 'VariableNames', { ...
    'dataset', 'query_id', 'gt_vx', 'gt_vy', 'fit1_vx', 'fit1_vy', 'fit2_vx', 'fit2_vy', ...
    'slope1_ms_px', 'slope2_ms_px', 'orth_scale_cos_theta', ...
    'rms_orth_plane1', 'rms_time_plane1_ms', 'rms_time_plane2_ms'});
writetable(tbl_fig_info, fullfile(out_res_dir, 'task2_figure_metrics.csv'));

fprintf('\nDone! All Part 1 results saved to: %s\n', out_res_dir);
fprintf('All Part 1 figures saved to: %s\n', out_fig_dir);

%% Helper Functions
function found = find_matching_dir(parent_dir, pattern)
    d = dir(fullfile(parent_dir, pattern));
    d = d([d.isdir]);
    if isempty(d)
        error('Could not locate directory matching "%s" inside "%s".', pattern, parent_dir);
    end
    found = fullfile(parent_dir, d(1).name);
end

function tbl_sum = build_summary_table(tbl_all, datasets)
    [G, sp_g, ds_g, st_g] = findgroups(tbl_all.split, tbl_all.dataset, tbl_all.setting);
    nG = max(G);
    rows = cell(nG, 11);
    for g = 1:nG
        sub = tbl_all(G == g, :);
        n_tot = height(sub);
        valid_mask = isfinite(sub.vx_px_s) & isfinite(sub.vy_px_s);
        n_val = sum(valid_mask);
        cov_pct = 100.0 * n_val / n_tot;

        if ds_g(g) == "E-MOTION"
            gt_all = datasets.EMOTION.queries.velocity_normal_px_s(sub.query_id + 1, :);
        else
            gt_all = datasets.DVSFLOW16.queries.velocity_normal_px_s(sub.query_id + 1, :);
        end
        errs = hypot(sub.vx_px_s(valid_mask) - gt_all(valid_mask, 1), ...
                     sub.vy_px_s(valid_mask) - gt_all(valid_mask, 2));

        if isempty(errs)
            med_e = NaN; mean_e = NaN; p75_e = NaN;
        else
            med_e = median(errs); mean_e = mean(errs); p75_e = prctile(errs, 75);
        end
        med_ms_all = median(sub.elapsed_ms);
        if any(valid_mask)
            med_ms_val = median(sub.elapsed_ms(valid_mask));
        else
            med_ms_val = NaN;
        end
        rows(g, :) = {sp_g(g), ds_g(g), st_g(g), n_val, n_tot, cov_pct, med_e, mean_e, p75_e, med_ms_all, med_ms_val};
    end
    tbl_sum = cell2table(rows, 'VariableNames', { ...
        'split', 'dataset', 'setting', 'n_valid', 'n_total', 'valid_pct', ...
        'median_err_px_s', 'mean_err_px_s', 'p75_err_px_s', 'median_time_all_ms', 'median_time_valid_ms'});
end

function print_task2_pairwise_summary(t2_pair)
    [G, sp_g, ds_g] = findgroups(t2_pair.split, t2_pair.dataset);
    for g = 1:max(G)
        sub = t2_pair(G == g, :);
        m12 = isfinite(sub.diff_fit1_fit2_px_s);
        m23 = isfinite(sub.diff_fit2_fit3_px_s);
        fprintf('  %-14s | %-9s | Fit1 vs Fit2 (n=%3d): med_diff=%6.2f, med_err1=%6.2f, med_err2=%6.2f | Fit2 vs Fit3 (n=%3d): med_diff=%6.2f, med_err2=%6.2f, med_err3=%6.2f\n', ...
            sp_g(g), ds_g(g), ...
            sum(m12), median(sub.diff_fit1_fit2_px_s(m12)), median(sub.err_fit1_px_s(m12)), median(sub.err_fit2_px_s(m12)), ...
            sum(m23), median(sub.diff_fit2_fit3_px_s(m23)), median(sub.err_fit2_px_s(m23)), median(sub.err_fit3_px_s(m23)));
    end
end

function print_task3_summary(t3_diag)
    [G, sp_g, ds_g] = findgroups(t3_diag.split, t3_diag.dataset);
    for g = 1:max(G)
        sub = t3_diag(G == g, :);
        m = sub.picked == 16;
        s = sub(m, :);
        fprintf('  %-14s | %-9s (n=%3d):\n', sp_g(g), ds_g(g), height(s));
        fprintf('    Units  : med |v_s - v_us| = %.2f px/s, max |v_1ms(s) - v_1ms(us)| = %.3e px/s\n', ...
            median(s.diff_sec_vs_us, 'omitnan'), max(s.diff_rescaled_1ms_check, [], 'omitnan'));
        fprintf('    Origin : max |v_rel - v_abs| (M1) = %.3e px/s, max |v_rel - v_abs| (OLS) = %.3e px/s\n', ...
            max(s.diff_origin_m1_rel_vs_abs, [], 'omitnan'), max(s.diff_origin_ols_rel_vs_abs, [], 'omitnan'));
        fprintf('    Cond(A): median cond([dx dy 1]) = %.2f vs median cond([x y 1]) = %.1f (ratio = %.0fx)\n', ...
            median(s.cond_ols_relative, 'omitnan'), median(s.cond_ols_absolute, 'omitnan'), ...
            median(s.cond_ols_absolute, 'omitnan') / median(s.cond_ols_relative, 'omitnan'));
        fprintf('    Scale  : max |v(0.5ms,1px) - v(1ms,2px)| = %.3e px/s\n', ...
            max(s.diff_scale_0p5ms1px_vs_1ms2px, [], 'omitnan'));
        fprintf('    MedErr : sec=%.2f, us=%.2f, 0.5ms=%.2f, 1ms=%.2f, 2ms=%.2f, (1ms,2px)=%.2f px/s\n', ...
            median(s.err_unit_seconds, 'omitnan'), median(s.err_unit_microseconds, 'omitnan'), ...
            median(s.err_scale_0p5ms_1px, 'omitnan'), median(s.err_scale_1ms_1px, 'omitnan'), ...
            median(s.err_scale_2ms_1px, 'omitnan'), median(s.err_scale_1ms_2px, 'omitnan'));
    end
end
