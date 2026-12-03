function fdSummaryTable(files, labels, out)
% fdSummaryTable  One LaTeX table from the finitediff_table_*.csv files written by finitediff_main_heaviside.m.
%   fdSummaryTable({'finitediff_table_separated_P8_h1e-05.csv', 'finitediff_table_smoothmax_P8_h1e-05.csv'}, ["separated", "smoothmax"])
% Writes finitediff_table_combined.tex (or the file name given as third argument): one block per run.
if nargin < 3, out = 'finitediff_table_combined.tex'; end
fid = fopen(out, 'w');
fprintf(fid, '\\begin{tabular}{lcccc}\\toprule\n');
fprintf(fid, 'Quantity & rel.\\ $L_2$ & rel.\\ $L_\\infty$ & max abs. & median rel. \\\\ \\midrule\n');
for k = 1:numel(files)
    T = readtable(files{k}, 'TextType', 'string');
    fprintf(fid, '\\multicolumn{5}{l}{\\textit{%s}} \\\\\n', labels(k));
    for i = 1:height(T)
        fprintf(fid, '%s & %s & %s & %s & %s \\\\\n', T.tex(i), texsci(T.relL2(i)), texsci(T.relLinf(i)), texsci(T.maxAbs(i)), texsci(T.medRel(i)));
    end
    if k < numel(files), fprintf(fid, '\\midrule\n'); end
end
fprintf(fid, '\\bottomrule\\end{tabular}\n');
fclose(fid);
fprintf('Wrote %s\n', out);
end

function s = texsci(v)
% 1.2e-05 -> $1.2\times10^{-5}$
if ~isfinite(v), s = '--'; return; end
t = sprintf('%.1e', v);  k = strfind(t, 'e');
s = sprintf('$%s\\times10^{%d}$', t(1:k-1), str2double(t(k+1:end)));
end
