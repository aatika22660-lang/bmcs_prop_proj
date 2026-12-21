function [H, rmse] = pa_hill_fit(Ce, idx, E0)
% PA_HILL_FIT  Fit the depth curve to one recording, by searching over Ce50 and the
% slope and solving for Emax at each try. A grid search rather than a solver,
% because it always returns something and never needs a toolbox.
if nargin < 3, E0 = 95; end
ok = ~isnan(Ce) & ~isnan(idx) & Ce >= 0;
Ce = Ce(ok); idx = idx(ok);
best = inf; H = struct('E0',E0,'Emax',E0,'Ce50',3,'g',2);
for Ce50 = 0.8:0.1:8
    for g = 0.8:0.2:6
        x = (Ce.^g)./(Ce50^g + Ce.^g);
        % idx = E0 - Emax*x, so Emax falls out of a one-parameter least squares
        Emax = max(1, min(E0, (x'*(E0 - idx))/max(eps, x'*x)));
        e = sqrt(mean((E0 - Emax*x - idx).^2));
        if e < best
            best = e; H = struct('E0',E0,'Emax',Emax,'Ce50',Ce50,'g',g);
        end
    end
end
rmse = best;
end
