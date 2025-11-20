function N = ShpFunc(nelnd, ndime, xii)
  N = zeros(nelnd,1);

  if (ndime == 1)
    % 1D 線性元素（2節點）
    N(1) = 0.5*(1 - xii(1));
    N(2) = 0.5*(1 + xii(1));

  elseif (ndime == 2)
    if (nelnd == 3)  % 三角形 T3
      N(1) = xii(1);
      N(2) = xii(2);
      N(3) = 1 - xii(1) - xii(2);

    elseif (nelnd == 6)  % 二次三角形 T6
      L1 = xii(1);
      L2 = xii(2);
      L3 = 1 - xii(1) - xii(2);
      N(1) = L1 * (2*L1 - 1);
      N(2) = L2 * (2*L2 - 1);
      N(3) = L3 * (2*L3 - 1);
      N(4) = 4 * L1 * L2;
      N(5) = 4 * L2 * L3;
      N(6) = 4 * L3 * L1;

    elseif (nelnd == 4)  % 四邊形 Q4
      xi = xii(1); eta = xii(2);
      N(1) = 0.25*(1 - xi)*(1 - eta);
      N(2) = 0.25*(1 + xi)*(1 - eta);
      N(3) = 0.25*(1 + xi)*(1 + eta);
      N(4) = 0.25*(1 - xi)*(1 + eta);

    elseif (nelnd == 8)  % 二次四邊形 Q8
      xi = xii(1); eta = xii(2);
      N(1) = -0.25*(1 - xi)*(1 - eta)*(1 + xi + eta);
      N(2) =  0.25*(1 + xi)*(1 - eta)*(xi - eta - 1);
      N(3) =  0.25*(1 + xi)*(1 + eta)*(xi + eta - 1);
      N(4) =  0.25*(1 - xi)*(1 + eta)*(eta - xi - 1);
      N(5) =  0.5*(1 - xi^2)*(1 - eta);
      N(6) =  0.5*(1 + xi)*(1 - eta^2);
      N(7) =  0.5*(1 - xi^2)*(1 + eta);
      N(8) =  0.5*(1 - xi)*(1 - eta^2);
    end

  elseif (ndime == 3)
    if (nelnd == 4)  % 四面體 T4（線性）
      L1 = xii(1);
      L2 = xii(2);
      L3 = xii(3);
      L4 = 1 - L1 - L2 - L3;
      N(1) = L1;
      N(2) = L2;
      N(3) = L3;
      N(4) = L4;

    elseif (nelnd == 10)  % 四面體 T10（二次）
      L1 = xii(1);
      L2 = xii(2);
      L3 = xii(3);
      L4 = 1 - L1 - L2 - L3;
      N(1) = L1 * (2*L1 - 1);
      N(2) = L2 * (2*L2 - 1);
      N(3) = L3 * (2*L3 - 1);
      N(4) = L4 * (2*L4 - 1);
      N(5) = 4 * L1 * L2;
      N(6) = 4 * L2 * L3;
      N(7) = 4 * L3 * L1;
      N(8) = 4 * L1 * L4;
      N(9) = 4 * L2 * L4;
      N(10)= 4 * L3 * L4;

    elseif (nelnd == 8)  % 六面體 H8（linear brick）
      xi = xii(1); eta = xii(2); zeta = xii(3);
      N(1) = 0.125*(1 - xi)*(1 - eta)*(1 - zeta);
      N(2) = 0.125*(1 + xi)*(1 - eta)*(1 - zeta);
      N(3) = 0.125*(1 + xi)*(1 + eta)*(1 - zeta);
      N(4) = 0.125*(1 - xi)*(1 + eta)*(1 - zeta);
      N(5) = 0.125*(1 - xi)*(1 - eta)*(1 + zeta);
      N(6) = 0.125*(1 + xi)*(1 - eta)*(1 + zeta);
      N(7) = 0.125*(1 + xi)*(1 + eta)*(1 + zeta);
      N(8) = 0.125*(1 - xi)*(1 + eta)*(1 + zeta);

    elseif (nelnd == 20)  % 六面體 H20（二次 brick element）
      % 二次 20-node brick 的形狀函數（僅供參考，可依需求改進）
      xi = xii(1); eta = xii(2); zeta = xii(3);
      % 定義一維形狀函數（對每個方向）
      N1 = 0.5 * xi * (xi - 1);
      N2 = 0.5 * xi * (xi + 1);
      N0 = 1 - xi^2;

      E1 = 0.5 * eta * (eta - 1);
      E2 = 0.5 * eta * (eta + 1);
      E0 = 1 - eta^2;

      Z1 = 0.5 * zeta * (zeta - 1);
      Z2 = 0.5 * zeta * (zeta + 1);
      Z0 = 1 - zeta^2;

      % 角點節點 (8)
      N(1) = N1 * E1 * Z1;
      N(2) = N2 * E1 * Z1;
      N(3) = N2 * E2 * Z1;
      N(4) = N1 * E2 * Z1;
      N(5) = N1 * E1 * Z2;
      N(6) = N2 * E1 * Z2;
      N(7) = N2 * E2 * Z2;
      N(8) = N1 * E2 * Z2;

      % 中點節點 (12)
      N(9)  = N0 * E1 * Z1;
      N(10) = N2 * E0 * Z1;
      N(11) = N0 * E2 * Z1;
      N(12) = N1 * E0 * Z1;
      N(13) = N1 * E1 * Z0;
      N(14) = N2 * E1 * Z0;
      N(15) = N2 * E2 * Z0;
      N(16) = N1 * E2 * Z0;
      N(17) = N0 * E1 * Z2;
      N(18) = N2 * E0 * Z2;
      N(19) = N0 * E2 * Z2;
      N(20) = N1 * E0 * Z2;
    end
  end
end
