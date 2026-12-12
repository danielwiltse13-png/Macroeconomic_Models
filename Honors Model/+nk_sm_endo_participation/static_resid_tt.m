function [T_order, T] = static_resid_tt(y, x, params, T_order, T)
if T_order >= 0
    return
end
T_order = 0;
if size(T, 1) < 11
    T = [T; NaN(11 - size(T, 1), 1)];
end
T(1) = params(2)*params(21)*y(24)^(-params(22));
T(2) = y(4)^(-params(5));
T(3) = (1-y(17))/y(17);
T(4) = y(20)^(-1);
T(5) = y(21)^(-1);
T(6) = y(10)^params(8);
T(7) = y(10)^(params(8)-1);
T(8) = (y(10)/(y(10)))^params(12);
T(9) = (y(6))*T(8);
T(10) = (y(3)/(y(3)))^params(14);
T(11) = (y(7)/(y(7)))^params(11);
end
