function w = IntegWt(ndime, nelnd, M)
    w = zeros(M,1);

    if ndime == 1
        % 2-point Gauss weights for 1D line element
        w(1) = 1.0;
        w(2) = 1.0;

    elseif ndime == 2
        if nelnd == 3  % T3 triangle, 1-point
            w(1) = 0.5;  % Area of reference triangle

        elseif nelnd == 6  % T6 triangle, 4-point (Dunavant rule)
            w(1) = -27/96;
            w(2) = 25/96;
            w(3) = 25/96;
            w(4) = 25/96;

        elseif nelnd == 4  % Q4, 2x2 Gauss
            w(:) = 1.0;  % each weight = 1 for 2x2 rule

        elseif nelnd == 8  % Q8, 3x3 Gauss
            % weights: [0.555555556, 0.888888889, 0.555555556]
            a = [0.555555556, 0.888888889, 0.555555556];
            cnt = 0;
            for i = 1:3
                for j = 1:3
                    cnt = cnt + 1;
                    w(cnt) = a(i) * a(j);
                end
            end
        end

    elseif ndime == 3
        if nelnd == 4  % T4 tetrahedron, 1-point
            w(1) = 1/6;  % Volume of reference tetrahedron

        elseif nelnd == 10  % T10 tetrahedron, 4-point
            w(:) = 1/24;  % 4-point rule, equal weights

        elseif nelnd == 8  % H8, 2x2x2 Gauss (8 points)
            w(:) = 1.0;  % Each Gauss point has weight 1

        elseif nelnd == 20  % H20, 3x3x3 Gauss (27 points)
            % weights: [0.555555556, 0.888888889, 0.555555556]
            a = [0.555555556, 0.888888889, 0.555555556];
            cnt = 0;
            for i = 1:3
                for j = 1:3
                    for k = 1:3
                        cnt = cnt + 1;
                        w(cnt) = a(i) * a(j) * a(k);
                    end
                end
            end
        end
    else
        error('Unsupported dimension.');
    end
end
