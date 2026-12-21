function R = pa_plant_reduce(A, B, slope, Tfit, dt)
% PA_PLANT_REDUCE  Step the full model, then fit a second-order model with dead
% time to the first Tfit minutes of its response.
%
% Why this exists: Lab 13 tunes against num and den, and Lab 14's Control System
% Designer needs a linear model. The full plant is fourth order with a curve on
% the end, and none of those tools will touch it in that form. Reducing it is
% what lets the rest of the design stay inside the methods the manual teaches.
if nargin < 5, dt = 0.01; end
t  = (0:dt:Tfit)';
sysCe = ss(A, B, [0 0 0 1], 0);
y = step(sysCe, t) * slope;      % slope converts concentration into index units
y = -y;                          % the index falls as the drug rises; work with a rise
K = y(end);
best = inf; R = struct();
for T1 = 0.5:0.05:12
    for T2 = 0.05:0.05:2
        if T2 >= T1, continue; end
        for L = 0:dt*5:1.5
            tm = max(0, t - L);
            if abs(T1-T2) < 1e-6, continue; end
            ym = K*(1 - (T1*exp(-tm/T1) - T2*exp(-tm/T2))/(T1-T2));
            ym(t < L) = 0;
            e = sqrt(mean((ym - y).^2));
            if e < best
                best = e; R.T1 = T1; R.T2 = T2; R.L = L;
            end
        end
    end
end
R.K    = K;
R.rmse = best;
R.num  = R.K;
R.den  = conv([R.T1 1], [R.T2 1]);
end
