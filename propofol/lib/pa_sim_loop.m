function S = pa_sim_loop(P, H, ctrl, p, scen, sup)
% PA_SIM_LOOP  One closed-loop run: controller, pump limits, patient, sensor.
% ctrl has kp, ki, kd and name. scen describes the disturbance. sup switches the
% supervisor on or off.
%
% The controller is discrete, which is why the sample time comes from the EEG
% epoch length: the loop cannot act faster than the measurement arrives.
if nargin < 6, sup = struct('on', false); end
Ts = p.Ts;  n = round(p.tEnd/Ts);
x  = zeros(4,1);
I  = 0; ePrev = 0; uPrev = 0;
S.t = (0:n-1)'*Ts;
S.u = zeros(n,1); S.idx = zeros(n,1); S.meas = zeros(n,1);
S.MAP = zeros(n,1); S.trust = true(n,1); S.target = zeros(n,1);
hold_meas = p.idxTarget;
for k = 1:n
    tNow = S.t(k);
    % --- what we are aiming at
    r = scen.target(tNow);
    % --- the patient
    Ce   = x(4);
    idx  = pa_hill(Ce, H);
    MAP  = p.MAP0 - p.cMAP*Ce;
    % --- the sensor: delay, noise, and whatever the scenario throws at it
    meas = idx + scen.noise(tNow);
    bad  = scen.artefact(tNow);
    if sup.on && bad
        meas  = hold_meas;        % do not believe it, hold the last good one
        trust = false;
    else
        hold_meas = meas;
        trust = true;
    end
    % --- the controller
    % The plant is REVERSE ACTING: more drug makes the index go DOWN. So the
    % error is taken as measurement minus target, not the other way round -
    % when the patient is lighter than we want, the index is high, and that has
    % to ask the pump for more. This is the same sign convention pa_plant_reduce
    % uses when it negates the step response before fitting.
    e  = meas - r;
    de = (e - ePrev)/Ts;
    if trust || ~sup.on
        I = I + e*Ts;
    end
    uRaw = ctrl.kp*e + ctrl.ki*I + ctrl.kd*de;
    u    = min(p.uMax, max(p.uMin, uRaw));
    % --- anti-windup by back-calculation: unwind the integrator by as much as
    % the pump could not deliver. Lab 13 saturates the signal but never does this,
    % and without it the integrator keeps climbing while the pump is stuck open.
    if ctrl.ki ~= 0
        I = I + (u - uRaw)*Ts/p.Tt;
    end
    % --- the safety veto
    if sup.on && (idx < 30 || MAP < p.MAPfloor)
        u = min(u, 0.25*p.uMax);
    end
    % --- step the patient forward
    dx = P.A*x + P.B*u;
    x  = x + dx*Ts;
    x(x < 0) = 0;
    S.u(k) = u; S.idx(k) = idx; S.meas(k) = meas;
    S.MAP(k) = MAP; S.trust(k) = trust; S.target(k) = r;
    ePrev = e; uPrev = u;
end
end
