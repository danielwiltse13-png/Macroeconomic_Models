function [T_order, T] = static_g1_tt(y, x, params, T_order, T)
if T_order >= 1
    return
end
[T_order, T] = nk_sm_endo_participation_OG.static_resid_tt(y, x, params, T_order, T);
T_order = 1;
if size(T, 1) < 16
    T = [T; NaN(16 - size(T, 1), 1)];
end
T(12) = getPowerDeriv(y(14)/y(9),params(15),1);
T(13) = getPowerDeriv(y(9)/y(14),1-params(15),1);
T(14) = getPowerDeriv(y(10),params(7),1);
T(15) = getPowerDeriv(y(10),params(7)-1,1);
T(16) = getPowerDeriv(y(20),(-1),1);
end
