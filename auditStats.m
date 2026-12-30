function Tab = auditStats(R, names, refIdx, tag)
% Recomputes mean, SD, range and PAIRED differences vs controller refIdx directly from R.
% R: N x controllers x metrics. Uses only base MATLAB (bootstrap CI + exact sign test).
[N, C, M] = size(R);
mn = {'EssentialPct','WaterShortfall','GridCost','BatteryCycles','SurvivalH','UnservedKWh'};
mn = mn(1:M);
fprintf('\n=== %s  (N = %d paired scenarios) ===\n', tag, N);
rng(123);  B = 5000;
rows = cell(C*M, 11);  r = 0;
for j = 1:C
    for i = 1:M
        x = R(:,j,i);  d = x - R(:,refIdx,i);
        bm = sort(mean(d(randi(N, N, B)), 1));
        ci = [bm(max(1,round(0.025*B))) bm(round(0.975*B))];
        r = r + 1;
        rows(r,:) = {names{j}, mn{i}, mean(x), std(x), min(x), max(x), ...
                     numel(unique(round(x, 8))), mean(d), ci(1), ci(2), signP(d)};
        if numel(unique(round(x, 8))) == 1
            fprintf('NOTE: %s / %s is constant across scenarios (%.4g).\n', names{j}, mn{i}, x(1));
        end
    end
end
Tab = cell2table(rows, 'VariableNames', {'Controller','Metric','Mean','SD','Min','Max', ...
    'UniqueValues','PairedDiffVsRef','CI95_low','CI95_high','SignTestP'});
for i = 1:M
    fprintf('\n%s\n', mn{i});
    fprintf('  %-16s %10s %10s %10s %10s\n', 'controller', 'mean', 'SD', 'min', 'max');
    for j = 1:C
        q = Tab(strcmp(Tab.Controller, names{j}) & strcmp(Tab.Metric, mn{i}), :);
        fprintf('  %-16s %10.4g %10.4g %10.4g %10.4g\n', names{j}, q.Mean, q.SD, q.Min, q.Max);
    end
end
end

function p = signP(d)
d = d(abs(d) > 1e-9);  n = numel(d);
if n == 0, p = 1; return, end
k = min(sum(d > 0), sum(d < 0));  j = 0:k;
p = min(1, 2*sum(exp(gammaln(n+1) - gammaln(j+1) - gammaln(n-j+1) + n*log(0.5))));
end
