function [residual, T_order, T] = dynamic_resid(y, x, params, steady_state, T_order, T)
if nargin < 6
    T_order = -1;
    T = NaN(9, 1);
end
[T_order, T] = nk_sm_endo_participation_OG.dynamic_resid_tt(y, x, params, steady_state, T_order, T);
residual = NaN(26, 1);
    residual(1) = (1) - (y(34)*y(32)/y(62));
    residual(2) = (y(34)) - (params(2)*(y(30)/y(56))^params(4));
    residual(3) = (y(52)) - (T(1)/T(2));
    residual(4) = ((y(52)*params(22)-params(12))*(1-y(43))/y(43)) - (y(34)*(1-params(5))*(params(22)*y(78)-params(12))*(1-y(69))/y(69)+y(45)-y(52));
    residual(5) = (y(50)) - (params(1)*(1-y(31)-params(22)*y(41)));
    residual(6) = (y(45)) - ((1-params(16))*(params(12)+y(52)*(1-params(22)))+params(16)*(T(3)*y(27)+y(34)*(1-params(5))*y(70)*(1-y(54))*params(8)));
    residual(7) = (y(29)) - (y(31)*y(27)*T(4));
    residual(8) = (y(47)) - ((1-params(9))*y(48)^(-params(7))+T(5)*y(21));
    residual(9) = (y(48)) - (params(7)/(params(7)-1)*y(38)/y(39));
    residual(10) = (y(38)) - (T(3)*y(29)+y(34)*params(9)*T(6)*y(64));
    residual(11) = (y(39)) - (y(29)+y(34)*params(9)*T(7)*y(65));
    residual(12) = (1) - ((1-params(9))*y(48)^(1-params(7))+params(9)*y(36)^(params(7)-1));
    residual(13) = (params(8)*(1-y(28))/y(42)) - (T(3)*y(27)-y(45)+y(34)*(1-params(5))*(1-y(54))*params(8)/y(68));
    residual(14) = (y(32)) - (T(8)*T(9));
    residual(15) = (y(37)) - ((steady_state(11))*(y(33)/(steady_state(7)))^params(10));
    residual(16) = (y(37)+y(33)) - (params(8)*y(28)*y(35)+y(6)*y(7)/y(36)+params(12)*y(41)+y(51));
    residual(17) = (y(29)) - (y(51)+y(30)+params(8)*y(35));
    residual(18) = (y(40)) - (y(49)-(1-params(5))*y(5));
    residual(19) = (y(41)) - (y(49)-y(31));
    residual(20) = (y(31)) - ((1-params(5))*y(5)+y(42)*y(35));
    residual(21) = (y(42)) - (params(6)*(y(40)/y(35))^params(15));
    residual(22) = (y(43)) - (params(6)*(y(35)/y(40))^(1-params(15)));
    residual(23) = (y(44)) - (y(35)/y(40));
    residual(24) = (log(y(27))) - (params(18)*log(y(1))+params(14)*x(1));
    residual(25) = (y(28)) - (params(17)*y(2)+(1-params(17))*params(25)+params(19)*x(3));
    residual(26) = (log(y(51))) - (params(24)*log(y(25))+(1-params(24))*log((steady_state(25)))+params(23)*x(2));
end
