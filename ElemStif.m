function kel = ElemStif(iel, ndime, nelnd, coor, conn, mate)
% ============================================================
% Hex8 element stiffness matrix
% 8 nodes, 3D elasticity, 2x2x2 Gauss integration
% ============================================================

E = mate(2);
nu = mate(3);

% Lamé constants
lambda = E*nu / ((1+nu)*(1-2*nu));
mu     = E/(2*(1+nu));

% Construct 6x6 elasticity matrix C (Voigt)
C = [ lambda+2*mu, lambda,       lambda,       0,    0,    0;
      lambda,      lambda+2*mu,  lambda,       0,    0,    0;
      lambda,      lambda,       lambda+2*mu,  0,    0,    0;
      0,           0,            0,            mu,   0,    0;
      0,           0,            0,            0,    mu,   0;
      0,           0,            0,            0,    0,    mu ];

% extract element node coordinates (3x8)
xe = zeros(3,8);
for a = 1:8
    xe(:,a) = coor(:, conn(a,iel));
end

% Gauss points (2x2x2)
g = [-1/sqrt(3), 1/sqrt(3)];
w = [1, 1];

kel = zeros(24,24);  % (8 nodes × 3 dof)

% Start Gauss integration
for i = 1:2
    for j = 1:2
        for k = 1:2

            xi  = g(i);
            eta = g(j);
            zeta = g(k);

            % Shape function derivatives wrt xi,eta,zeta
            dN = dNdxi_Hex8(xi, eta, zeta);   % (8×3)

            % Jacobian
            J = dN' * xe';   % (3×3)

            detJ = det(J);
            if detJ <= 0
                error('ERROR: Hex8 element %d det(J) = %f <= 0 !!', iel, detJ);
            end

            invJ = inv(J);

            % dN/dx = dN/dxi * invJ
            dNdx = dN * invJ;   % (8×3)

            % Build B matrix (6×24)
            B = zeros(6,24);
            for a = 1:8
                ia = (a-1)*3 + 1;

                B(1, ia)   = dNdx(a,1);
                B(2, ia+1) = dNdx(a,2);
                B(3, ia+2) = dNdx(a,3);

                B(4, ia+1) = dNdx(a,3);
                B(4, ia+2) = dNdx(a,2);

                B(5, ia)   = dNdx(a,3);
                B(5, ia+2) = dNdx(a,1);

                B(6, ia)   = dNdx(a,2);
                B(6, ia+1) = dNdx(a,1);
            end

            kel = kel + B' * C * B * detJ * w(i) * w(j) * w(k);

        end
    end
end

end
