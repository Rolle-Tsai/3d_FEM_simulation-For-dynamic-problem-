function rel = ElemTrac(it, ndime, coor, conn, trac)

iel   = trac(1,it);
iface = trac(2,it);

Tx = trac(3,it);
Ty = trac(4,it);
Tz = trac(5,it);
T = [Tx; Ty; Tz];

faces = [
    1 2 3 4;  % 1
    5 6 7 8;  % 2
    1 2 6 5;  % 3
    4 3 7 8;  % 4
    1 5 8 4;  % 5
    2 3 7 6   % 6
];

fn = faces(iface,:);
xe = coor(:, conn(fn, iel));   % 3×4

gp = [-1/sqrt(3), -1/sqrt(3);
       1/sqrt(3), -1/sqrt(3);
       1/sqrt(3),  1/sqrt(3);
      -1/sqrt(3),  1/sqrt(3)];

w = [1 1 1 1];

rel = zeros(12,1);

for k = 1:4
    xi = gp(k,1);
    eta= gp(k,2);

    N = 0.25 * [(1-xi)*(1-eta);
                (1+xi)*(1-eta);
                (1+xi)*(1+eta);
                (1-xi)*(1+eta)];

    dN_dxi = 0.25 * [ -(1-eta), -(1-xi);
                       +(1-eta), -(1+xi);
                       +(1+eta), +(1+xi);
                       -(1+eta), +(1-xi) ];

    J = xe * dN_dxi;   % 3×2

    dA = norm( cross(J(:,1), J(:,2)) );

    rel = rel + kron(N, T)*dA*w(k);
end

end
