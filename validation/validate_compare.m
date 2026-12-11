% validate_compare.m -- Universal CSV signal comparator for ctrlpp validation.
%
% Usage: octave --no-gui validate_compare.m <ref.csv> <cand.csv> [atol] [rtol] [output_dir]
%                                           [atol_<column>=value | rtol_<column>=value
%                                            | block=<prefix> ...]
%
% Compares two CSV files column-by-column. Both must have identical column
% headers (first row). Comparison uses combined absolute + relative tolerance:
%   pass iff |ref - cand| <= atol + rtol * |ref|   for every element.
%
% Each trailing argument overrides one of the pair for the column whose header
% it names; a column it does not name keeps the case-wide atol and rtol. An
% override naming no column, or carrying no finite non-negative value, is an
% error rather than a silently unused bound.
%
% A column whose header starts with info_ is compared and reported, marked INFO,
% but never enters the verdict.
%
% block=<prefix> groups the columns whose header starts with <prefix>_ into
% blocks of the headers that agree up to their last _, such as the entries of
% one matrix. Their relative errors and digits are taken against the block's
% largest reference magnitude rather than each entry's own, so an entry that is
% zero in the reference does not read as disagreement at rounding level. The
% verdict's per-entry bounds are unchanged.
%
% When output_dir is given, writes:
%   - Per-signal overlay + error plots (PNG)
%   - report.md with statistics and embedded images
%
% Exits with code 0 on PASS, 1 on FAIL, 2 on error.

function validate_compare()
    warning('off', 'Octave:graphics-toolkit');
    graphics_toolkit('gnuplot');

    args = argv();

    if numel(args) < 2
        fprintf(2, 'usage: validate_compare.m <ref.csv> <cand.csv> [atol] [rtol] [output_dir] [atol_<column>=v | rtol_<column>=v | block=<prefix> ...]\n');
        exit(2);
    end

    ref_file  = args{1};
    cand_file = args{2};

    atol = 1e-10;
    rtol = 1e-8;
    output_dir = '';
    if numel(args) >= 3, atol = str2double(args{3}); end
    if numel(args) >= 4, rtol = str2double(args{4}); end
    if numel(args) >= 5, output_dir = args{5}; end
    overrides = args(6:end);
    is_block = strncmp(overrides, 'block=', 6);
    block_prefixes = cellfun(@(a) a(7:end), overrides(is_block), 'UniformOutput', false);
    overrides = overrides(~is_block);

    [ref_hdr,  ref_data]  = load_csv(ref_file);
    [cand_hdr, cand_data] = load_csv(cand_file);

    if numel(ref_hdr) ~= numel(cand_hdr)
        fprintf(2, 'FAIL: column count mismatch (%d vs %d)\n', numel(ref_hdr), numel(cand_hdr));
        exit(1);
    end

    for i = 1:numel(ref_hdr)
        if ~strcmp(ref_hdr{i}, cand_hdr{i})
            fprintf(2, 'FAIL: column %d header mismatch: "%s" vs "%s"\n', i, ref_hdr{i}, cand_hdr{i});
            exit(1);
        end
    end

    if size(ref_data, 1) ~= size(cand_data, 1)
        fprintf(2, 'FAIL: row count mismatch (%d vs %d)\n', size(ref_data, 1), size(cand_data, 1));
        exit(1);
    end

    [col_atol, col_rtol, per_column] = column_tolerances(overrides, ref_hdr, atol, rtol);
    [block_of, block_scale] = column_blocks(block_prefixes, ref_hdr, ref_data);

    n_rows = size(ref_data, 1);
    n_cols = numel(ref_hdr);
    is_timeseries = n_rows > 1;

    % Detect time column
    time_col = 0;
    if is_timeseries
        for i = 1:n_cols
            if strcmp(ref_hdr{i}, 'time') || strcmp(ref_hdr{i}, 't')
                time_col = i;
                break;
            end
        end
    end

    % Compute per-column statistics
    all_pass = true;
    col_stats = struct();

    for col = 1:n_cols
        r = ref_data(:, col);
        c = cand_data(:, col);
        err = abs(r - c);
        tol = col_atol(col) + col_rtol(col) * abs(r);
        violations = err > tol;

        s.name = ref_hdr{col};
        s.max_abs_err = max(err);
        s.mean_abs_err = mean(err);
        s.std_err = std(err);

        if block_of(col) > 0
            [s.max_rel_err, s.mean_rel_err, s.rel_l2] = block_relative(err, block_scale(:, block_of(col)));
        else
            [s.max_rel_err, s.mean_rel_err, s.rel_l2] = entry_relative(r, err);
        end

        % Digits of agreement: -log10(max relative error)
        if s.max_rel_err > 0
            s.digits = -log10(s.max_rel_err);
        else
            s.digits = Inf;
        end

        % Error growth rate (time-series only)
        s.growth_rate = NaN;
        s.growth_class = 'n/a';
        if is_timeseries && n_rows > 10 && col ~= time_col
            nz_err = err > eps;
            if sum(nz_err) > 10
                if time_col > 0
                    t_nz = ref_data(nz_err, time_col);
                else
                    t_nz = find(nz_err);
                end
                log_err = log10(err(nz_err));
                % Linear fit: log10(err) = a*t + b
                p = polyfit(t_nz, log_err, 1);
                s.growth_rate = p(1);
                if abs(p(1)) < 0.01
                    s.growth_class = 'stable';
                elseif p(1) < 0.1
                    s.growth_class = 'linear';
                else
                    s.growth_class = 'exponential';
                end
            else
                s.growth_class = 'negligible';
            end
        end

        s.pass = ~any(violations);
        s.info = strncmp(ref_hdr{col}, 'info_', 5);

        bound = '';
        if per_column(col)
            bound = sprintf('  per-column atol=%.3e rtol=%.3e', col_atol(col), col_rtol(col));
        end

        if s.info
            fprintf('INFO  %-20s  max_err=%.3e  digits=%.1f  information only%s\n', ref_hdr{col}, max(err), s.digits, bound);
        elseif any(violations)
            worst_idx = find(err == max(err(violations)), 1);
            fprintf('FAIL  %-20s  max_err=%.3e  at row %d  (ref=%.6e  cand=%.6e  tol=%.3e)%s\n', ...
                    ref_hdr{col}, max(err(violations)), worst_idx, r(worst_idx), c(worst_idx), tol(worst_idx), bound);
            all_pass = false;
        else
            fprintf('PASS  %-20s  max_err=%.3e  digits=%.1f%s\n', ref_hdr{col}, max(err), s.digits, bound);
        end

        col_stats(col).s = s;
    end

    % Generate analysis outputs if output_dir given
    if ~isempty(output_dir)
        if is_timeseries
            generate_timeseries_plots(ref_hdr, ref_data, cand_data, time_col, output_dir);
        else
            generate_algebraic_plot(ref_hdr, ref_data, cand_data, output_dir);
        end

        tolerances = struct('atol', atol, 'rtol', rtol, 'col_atol', col_atol, 'col_rtol', col_rtol, 'per_column', per_column);
        write_report(ref_hdr, col_stats, all_pass, tolerances, block_prefixes, n_rows, is_timeseries, time_col, output_dir);
    end

    if all_pass
        exit(0);
    else
        exit(1);
    end
end

function [col_atol, col_rtol, per_column] = column_tolerances(overrides, headers, atol, rtol)
    n_cols = numel(headers);
    col_atol = repmat(atol, 1, n_cols);
    col_rtol = repmat(rtol, 1, n_cols);
    per_column = false(1, n_cols);

    for i = 1:numel(overrides)
        tok = regexp(overrides{i}, '^(atol|rtol)_([^=]+)=(.+)$', 'tokens', 'once');
        if isempty(tok)
            fprintf(2, 'ERROR: malformed tolerance override "%s"\n', overrides{i});
            exit(2);
        end
        col = find(strcmp(headers, tok{2}));
        value = str2double(tok{3});
        if isempty(col)
            fprintf(2, 'ERROR: tolerance override "%s" names no column\n', overrides{i});
            exit(2);
        end
        if ~isfinite(value) || value < 0
            fprintf(2, 'ERROR: tolerance override "%s" is not a finite non-negative number\n', overrides{i});
            exit(2);
        end
        if strcmp(tok{1}, 'atol')
            col_atol(col) = value;
        else
            col_rtol(col) = value;
        end
        per_column(col) = true;
    end
end

function [max_rel, mean_rel, rel_l2] = entry_relative(r, err)
    % Use a robust threshold to avoid division by near-zero reference values
    ref_scale = max(abs(r));
    nz_thresh = max(eps, ref_scale * 1e-12);
    nz = abs(r) > nz_thresh;
    rel_err = zeros(size(r));
    if any(nz)
        rel_err(nz) = err(nz) ./ abs(r(nz));
        max_rel = max(rel_err(nz));
        mean_rel = mean(rel_err(nz));
    else
        max_rel = 0;
        mean_rel = 0;
    end

    % Relative L2 norm: ||e||_2 / ||ref||_2
    ref_norm = norm(r);
    if ref_norm > eps
        rel_l2 = norm(err) / ref_norm;
    else
        rel_l2 = 0;
    end
end

% scale holds the block's largest reference magnitude and its largest column norm.
function [max_rel, mean_rel, rel_l2] = block_relative(err, scale)
    max_rel = 0;
    mean_rel = 0;
    rel_l2 = 0;
    if scale(1) > eps
        max_rel = max(err) / scale(1);
        mean_rel = mean(err) / scale(1);
    end
    if scale(2) > eps
        rel_l2 = norm(err) / scale(2);
    end
end

function [block_of, block_scale] = column_blocks(prefixes, headers, ref_data)
    block_of = zeros(1, numel(headers));
    keys = {};
    for i = 1:numel(prefixes)
        cols = find(strncmp(headers, [prefixes{i}, '_'], numel(prefixes{i}) + 1));
        if isempty(prefixes{i}) || isempty(cols)
            fprintf(2, 'ERROR: block "%s" names no column\n', prefixes{i});
            exit(2);
        end
        for col = cols
            key = headers{col}(1:find(headers{col} == '_', 1, 'last') - 1);
            if ~any(strcmp(keys, key))
                keys{end + 1} = key;
            end
            block_of(col) = find(strcmp(keys, key));
        end
    end

    block_scale = zeros(2, numel(keys));
    for b = 1:numel(keys)
        block = ref_data(:, block_of == b);
        block_scale(:, b) = [max(abs(block(:))); max(sqrt(sum(block .^ 2, 1)))];
    end
end

function generate_timeseries_plots(headers, ref_data, cand_data, time_col, output_dir)
    if time_col > 0
        x_axis = ref_data(:, time_col);
        x_label = headers{time_col};
    else
        x_axis = (1:size(ref_data, 1))';
        x_label = 'sample';
    end

    for col = 1:numel(headers)
        if col == time_col
            continue;
        end

        r = ref_data(:, col);
        c = cand_data(:, col);
        err = abs(r - c);

        f = figure('visible', 'off');

        subplot(2, 1, 1);
        plot(x_axis, r, 'b-', 'linewidth', 1.5);
        hold on;
        plot(x_axis, c, 'r--', 'linewidth', 1.5);
        hold off;
        ylabel(headers{col});
        legend('octave', 'ctrlpp', 'location', 'best');
        title(sprintf('%s: overlay', headers{col}));
        grid on;

        subplot(2, 1, 2);
        semilogy(x_axis, max(err, eps), 'k-', 'linewidth', 1.0);
        xlabel(x_label);
        ylabel('|error|');
        title(sprintf('%s: absolute error', headers{col}));
        grid on;

        png_path = fullfile(output_dir, [headers{col}, '.png']);
        print(f, png_path, '-dpng', '-r150');
        close(f);
    end
end

function generate_algebraic_plot(headers, ref_data, cand_data, output_dir)
    n = numel(headers);
    ref_vals = ref_data(1, :);
    cand_vals = cand_data(1, :);

    f = figure('visible', 'off');

    x = 1:n;
    bar_width = 0.35;
    bar(x - bar_width/2, ref_vals, bar_width, 'facecolor', [0.2 0.4 0.8]);
    hold on;
    bar(x + bar_width/2, cand_vals, bar_width, 'facecolor', [0.8 0.2 0.2]);
    hold off;

    set(gca, 'xtick', x, 'xticklabel', headers);
    legend('octave', 'ctrlpp', 'location', 'best');
    title('Algebraic comparison');
    ylabel('value');
    grid on;

    % Add error annotations
    for i = 1:n
        err = abs(ref_vals(i) - cand_vals(i));
        y_pos = max(abs(ref_vals(i)), abs(cand_vals(i)));
        text(i, y_pos * 1.05, sprintf('err=%.1e', err), 'horizontalalignment', 'center', 'fontsize', 7);
    end

    png_path = fullfile(output_dir, 'comparison.png');
    print(f, png_path, '-dpng', '-r150');
    close(f);
end

function write_report(headers, col_stats, all_pass, tolerances, block_prefixes, n_rows, is_timeseries, time_col, output_dir)
    report_path = fullfile(output_dir, 'report.md');
    fid = fopen(report_path, 'w');

    % Extract case name from output_dir path
    [parent_dir, ~] = fileparts(output_dir);
    [~, case_name] = fileparts(parent_dir);

    if all_pass
        verdict = 'PASS';
    else
        verdict = 'FAIL';
    end

    fprintf(fid, '# Validation: %s\n\n', case_name);
    fprintf(fid, '- **Date**: %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    fprintf(fid, '- **Verdict**: **%s**\n', verdict);
    fprintf(fid, '- **Rows**: %d\n', n_rows);
    if any(arrayfun(@(c) c.s.info, col_stats))
        fprintf(fid, '- **Information only**: signals marked INFO are reported and excluded from the verdict\n');
    end
    if ~isempty(block_prefixes)
        fprintf(fid, ['- **Block-scaled**: the relative error and digits of a signal under %s are taken ', ...
                      'against the largest reference magnitude of its block, the signals that share its ', ...
                      'name up to the last `_`; the verdict''s bounds stay per entry\n'], ...
                strjoin(cellfun(@(p) ['`', p, '_*`'], block_prefixes, 'UniformOutput', false), ', '));
    end
    if any(tolerances.per_column)
        fprintf(fid, '- **Tolerances**: atol=%.0e, rtol=%.0e case-wide; per-signal overrides below\n\n', tolerances.atol, tolerances.rtol);
    else
        fprintf(fid, '- **Tolerances**: atol=%.0e, rtol=%.0e\n\n', tolerances.atol, tolerances.rtol);
    end

    fprintf(fid, '## Per-signal statistics\n\n');
    fprintf(fid, '| Signal | Max abs | Mean abs | Std err | Max rel | Mean rel | Digits | Rel L2 |');
    if is_timeseries
        fprintf(fid, ' Growth | Class |');
    end
    fprintf(fid, ' Result |\n');

    fprintf(fid, '|--------|---------|----------|---------|---------|----------|--------|--------|');
    if is_timeseries
        fprintf(fid, '--------|-------|');
    end
    fprintf(fid, '--------|\n');

    for col = 1:numel(headers)
        s = col_stats(col).s;
        if s.info
            result_str = 'INFO';
        elseif s.pass
            result_str = 'PASS';
        else
            result_str = 'FAIL';
        end

        if isinf(s.digits)
            digits_str = 'exact';
        else
            digits_str = sprintf('%.1f', s.digits);
        end

        fprintf(fid, '| %s | %.2e | %.2e | %.2e | %.2e | %.2e | %s | %.2e |', ...
                s.name, s.max_abs_err, s.mean_abs_err, s.std_err, ...
                s.max_rel_err, s.mean_rel_err, digits_str, s.rel_l2);

        if is_timeseries
            if isnan(s.growth_rate)
                fprintf(fid, ' n/a | %s |', s.growth_class);
            else
                fprintf(fid, ' %.2e | %s |', s.growth_rate, s.growth_class);
            end
        end

        fprintf(fid, ' %s |\n', result_str);
    end

    if any(tolerances.per_column)
        write_tolerance_table(fid, headers, tolerances);
    end

    fprintf(fid, '\n## Plots\n\n');

    if is_timeseries
        for col = 1:numel(headers)
            if col == time_col
                continue;
            end
            fprintf(fid, '### %s\n\n', headers{col});
            fprintf(fid, '![%s](%s.png)\n\n', headers{col}, headers{col});
        end
    else
        fprintf(fid, '![comparison](comparison.png)\n\n');
    end

    fclose(fid);
end

function write_tolerance_table(fid, headers, tolerances)
    fprintf(fid, '\n## Per-signal tolerances\n\n');
    fprintf(fid, '| Signal | atol | rtol | Bound |\n');
    fprintf(fid, '|--------|------|------|-------|\n');
    for col = 1:numel(headers)
        if tolerances.per_column(col)
            origin = 'per-column';
        else
            origin = 'case-wide';
        end
        fprintf(fid, '| %s | %.3e | %.3e | %s |\n', headers{col}, tolerances.col_atol(col), tolerances.col_rtol(col), origin);
    end
end

function [headers, data] = load_csv(filename)
    fid = fopen(filename, 'r');
    if fid == -1
        fprintf(2, 'ERROR: cannot open %s\n', filename);
        exit(2);
    end

    hdr_line = fgetl(fid);
    hdr_line = strtrim(hdr_line);
    if hdr_line(1) == '#'
        hdr_line = hdr_line(2:end);
    end
    headers = strtrim(strsplit(hdr_line, ','));

    data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line) || isempty(strtrim(line))
            continue;
        end
        vals = str2double(strsplit(strtrim(line), ','));
        data = [data; vals];
    end

    fclose(fid);
end

validate_compare();
