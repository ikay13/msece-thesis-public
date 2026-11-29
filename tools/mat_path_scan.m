% mat_path_scan.m - read-only: list every .mat under ROOT and report text values that look like
% absolute local paths (a Windows user folder, OneDrive, a Unix home folder). Writes nothing.
% Set ROOT before running:  ROOT = '...'; run('...\mat_path_scan.m')
pat = '(?i)([A-Z]:[\\/]+Users[\\/]|OneDrive|/home/)';
files = dir(fullfile(ROOT, '**', '*.mat'));
fprintf('MAT files: %d\n', numel(files));
for k = 1:numel(files)
    f = fullfile(files(k).folder, files(k).name);
    S = load(f);
    hits = mps_walk(S, files(k).name, pat, {});
    info = whos('-file', f);
    fprintf('%s : %d variables, %d path-like strings\n', strrep(f, ROOT, '.'), numel(info), numel(hits));
    for h = 1:min(numel(hits), 6)
        fprintf('    %s\n', hits{h});
    end
end

function hits = mps_walk(v, name, pat, hits)
if numel(hits) > 50, return; end
if ischar(v) || isstring(v)
    s = string(v);
    for i = 1:numel(s)
        if ~ismissing(s(i)) && ~isempty(regexp(s(i), pat, 'once'))
            hits{end+1} = sprintf('%s = %s', name, extractBefore(s(i) + "", min(strlength(s(i)), 90) + 1)); %#ok<AGROW>
        end
    end
elseif iscell(v)
    for i = 1:numel(v)
        hits = mps_walk(v{i}, sprintf('%s{%d}', name, i), pat, hits);
    end
elseif isstruct(v)
    fn = fieldnames(v);
    for j = 1:numel(v)
        for i = 1:numel(fn)
            hits = mps_walk(v(j).(fn{i}), sprintf('%s.%s', name, fn{i}), pat, hits);
        end
    end
elseif istable(v)
    hits = mps_walk(table2cell(v), [name '{table}'], pat, hits);
elseif isobject(v) && ~isa(v, 'function_handle')
    w = warning('off', 'all');
    try
        p = properties(v);
        for j = 1:min(numel(v), 5)
            for i = 1:numel(p)
                try
                    hits = mps_walk(v(j).(p{i}), sprintf('%s.%s', name, p{i}), pat, hits);
                catch
                end
            end
        end
    catch
    end
    warning(w);
end
end
