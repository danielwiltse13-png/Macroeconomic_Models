function [T_order, T] = dynamic_g1_tt(y, x, params, steady_state, T_order, T)
if T_order >= 1
    return
end
[T_order, T] = nk_sm_endo_participation_OG.dynamic_resid_tt(y, x, params, steady_state, T_order, T);
T_order = 1;
if size(T, 1) < 13
    T = [T; NaN(13 - size(T, 1), 1)];
end
T(10) = getPowerDeriv(y(30)/y(56),params(4),1);
T(11) = getPowerDeriv(y(40)/y(35),params(15),1);
T(12) = getPowerDeriv(y(35)/y(40),1-params(15),1);
T(13) = getPowerDeriv(y(46),(-1),1);
end
