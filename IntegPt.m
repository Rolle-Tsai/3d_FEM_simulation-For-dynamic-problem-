function xi = IntegPt(ndime, nelnd, M)
  xi = zeros(ndime, M);

  if ndime == 1
    % 2-point Gauss for 1D
    xi(1,1) = -0.577350269;
    xi(1,2) =  0.577350269;

  elseif ndime == 2
    if nelnd == 3  % T3, 1-point
      xi(:,1) = [1/3; 1/3];

    elseif nelnd == 6  % T6, 4-point
      xi(:,1) = [1/3; 1/3];
      xi(:,2) = [0.6; 0.2];
      xi(:,3) = [0.2; 0.6];
      xi(:,4) = [0.2; 0.2];

    elseif nelnd == 4  % Q4, 2x2 Gauss
      xi(:,1) = [-0.577350269; -0.577350269];
      xi(:,2) = [ 0.577350269; -0.577350269];
      xi(:,3) = [-0.577350269;  0.577350269];
      xi(:,4) = [ 0.577350269;  0.577350269];

    elseif nelnd == 8  % Q8, 3x3 Gauss (9 points)
      a = 0.774596669;
      xi(:,1) = [-a; -a];
      xi(:,2) = [ 0; -a];
      xi(:,3) = [ a; -a];
      xi(:,4) = [-a;  0];
      xi(:,5) = [ 0;  0];
      xi(:,6) = [ a;  0];
      xi(:,7) = [-a;  a];
      xi(:,8) = [ 0;  a];
      xi(:,9) = [ a;  a];
    end

  elseif ndime == 3
    if nelnd == 4  % Tetrahedron (T4), 1-point
      xi(:,1) = [0.25; 0.25; 0.25];

    elseif nelnd == 10  % T10, 4-point tetrahedral
      xi(:,1) = [0.58541020; 0.13819660; 0.13819660];
      xi(:,2) = [0.13819660; 0.58541020; 0.13819660];
      xi(:,3) = [0.13819660; 0.13819660; 0.58541020];
      xi(:,4) = [0.13819660; 0.13819660; 0.13819660];

    elseif nelnd == 8  % Hexahedron (H8), 2x2x2 Gauss (8 points)
      a = 0.577350269;
      cnt = 0;
      for i = [-a a]
        for j = [-a a]
          for k = [-a a]
            cnt = cnt + 1;
            xi(:,cnt) = [i; j; k];
          end
        end
      end

    elseif nelnd == 20  % H20, 3x3x3 Gauss (27 points)
      a = 0.774596669;
      b = 0.0;
      points = [-a b a];
      cnt = 0;
      for i = 1:3
        for j = 1:3
          for k = 1:3
            cnt = cnt + 1;
            xi(:,cnt) = [points(i); points(j); points(k)];
          end
        end
      end
    end
  else
    error('Unsupported dimension.');
  end
end
