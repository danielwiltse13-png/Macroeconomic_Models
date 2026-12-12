function [T_order, T] = dynamic_g1_tt(y, x, params, steady_state, T_order, T)
if T_order >= 1
    return
end
[T_order, T] = nk_sm_endo_participation.dynamic_resid_tt(y, x, params, steady_state, T_order, T);
T_order = 1;
if size(T, 1) < 13
    T = [T; NaN(13 - size(T, 1), 1)];
end
T(10) = getPowerDeriv(y(33)/y(62),params(5),1);
T(11) = getPowerDeriv(y(43)/y(38),params(16),1);
T(12) = getPowerDeriv(y(38)/y(43),1-params(16),1);
T(13) = getPowerDeriv(y(49),(-1),1);
end
