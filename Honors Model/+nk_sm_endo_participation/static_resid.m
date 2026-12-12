function [residual, T_order, T] = static_resid(y, x, params, T_order, T)
if nargin < 5
    T_order = -1;
    T = NaN(11, 1);
end
[T_order, T] = nk_sm_endo_participation.static_resid_tt(y, x, params, T_order, T);
residual = NaN(29, 1);
    residual(1) = (1) - (y(8)*y(6)/y(10));
    residual(2) = (y(8)) - (params(3));
    residual(3) = (y(26)) - (T(1)/T(2));
    residual(4) = ((y(26)*params(23)-params(13))*T(3)) - (T(3)*(y(26)*params(23)-params(13))*y(8)*(1-params(6))+y(19)-y(26));
    residual(5) = (y(24)) - (params(2)*(1-y(5)-params(23)*y(15)));
    residual(6) = (y(19)) - ((1-params(17))*(params(13)+y(26)*(1-params(23)))+params(17)*(T(4)*y(1)+y(8)*(1-params(6))*y(18)*(1-y(2))*params(9)));
    residual(7) = (y(3)) - (y(5)*y(1)*T(5));
    residual(8) = (y(21)) - ((1-params(10))*y(22)^(-params(8))+y(21)*params(10)*T(6));
    residual(9) = (y(22)) - (params(8)/(params(8)-1)*y(12)/y(13));
    residual(10) = (y(12)) - (T(4)*y(3)+y(12)*T(6)*y(8)*params(10));
    residual(11) = (y(13)) - (y(3)+y(13)*y(8)*params(10)*T(7));
    residual(12) = (1) - ((1-params(10))*y(22)^(1-params(8))+params(10)*T(7));
    residual(13) = ((1-y(2))*params(9)/y(16)) - (T(4)*y(1)-y(19)+y(8)*(1-params(6))*(1-y(2))*params(9)/y(16));
    residual(14) = (y(6)) - (T(9)*T(10));
    residual(15) = (y(11)) - ((y(11))*T(11));
    residual(16) = (y(11)+y(7)) - (y(2)*params(9)*y(9)+y(6)*y(7)/y(10)+params(13)*y(15)+y(25));
    residual(17) = (y(3)) - (y(25)+y(4)+params(9)*y(9));
    residual(18) = (y(14)) - (y(23)-(1-params(6))*y(5));
    residual(19) = (y(15)) - (y(23)-y(5));
    residual(20) = (y(5)) - ((1-params(6))*y(5)+y(16)*y(9));
    residual(21) = (y(16)) - (params(7)*(y(14)/y(9))^params(16));
    residual(22) = (y(17)) - (params(7)*(y(9)/y(14))^(1-params(16)));
    residual(23) = (y(18)) - (y(9)/y(14));
    residual(24) = (log(y(1))) - (log(y(1))*params(19)+params(15)*x(1));
    residual(25) = (y(2)) - (y(2)*params(18)+(1-params(18))*params(26)+params(20)*x(3));
    residual(26) = (log(y(25))) - (log(y(25))*params(25)+(1-params(25))*log((y(25)))+params(24)*x(2));
    residual(27) = (y(27)) - (y(11)-y(2)*params(9)*y(9)-params(13)*y(15)-y(25));
    residual(28) = (y(28)) - (params(13)*y(15));
    residual(29) = (y(29)) - (y(2)*params(9)*y(9));
end
