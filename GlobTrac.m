function rglob = GlobTrac(ndime, nnode, nelem, nelnd, ntrac, mate, coor, conn, trac)

rglob = zeros(ndime*nnode, 1);

% Hex8 faces (標準 FEM 順序)
faces = [
    1 2 3 4;  % face 1 bottom
    5 6 7 8;  % face 2 top
    1 2 6 5;  % face 3 front
    4 3 7 8;  % face 4 back
    1 5 8 4;  % face 5 left
    2 3 7 6   % face 6 right
];

for it = 1:ntrac

    iel   = trac(1,it);
    iface = trac(2,it);

    rel = ElemTrac(it, ndime, coor, conn, trac);  % 12 × 1 traction vector

    % 取出作用在此面上的 4 個 local 節點
    fn = faces(iface, :);   % (1×4)

    for a = 1:4
        node = conn(fn(a), iel);   % global node number

        % accumulate nodal traction
        rglob( (node-1)*3 + 1 : (node-1)*3 + 3 ) = ...
            rglob( (node-1)*3 + 1 : (node-1)*3 + 3 ) + ...
            rel( (a-1)*3 + 1 : (a-1)*3 + 3 );
    end

end

end
