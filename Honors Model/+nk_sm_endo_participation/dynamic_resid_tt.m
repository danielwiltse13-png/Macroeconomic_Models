function [T_order, T] = dynamic_resid_tt(y, x, params, steady_state, T_order, T)
if T_order >= 0
    return
end
T_order = 0;
if size(T, 1) < 9
    T = [T; NaN(9 - size(T, 1), 1)];
end
T(1) = params(2)*params(21)*y(53)^(-params(22));
T(2) = y(33)^(-params(5));
T(3) = y(49)^(-1);
T(4) = y(50)^(-1);
T(5) = params(10)*y(39)^params(8);
T(6) = y(68)^params(8);
T(7) = y(68)^(params(8)-1);
T(8) = (steady_state(6))*(y(39)/(steady_state(10)))^params(12);
T(9) = (y(32)/(steady_state(3)))^params(14);
end
