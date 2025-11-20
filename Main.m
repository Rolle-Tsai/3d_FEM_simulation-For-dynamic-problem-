filename = 'C:\Users\zxc43\Documents\MATLAB\R14522542_蔡承儒_HW1\Q1_input_file.txt';
infile = fopen(filename);

%% ======================= READ INPUT ==========================
[ndime,nnode,nelem,nelnd,npres,ntrac,mate,coor,conn,pres,trac] = ReadInput6(infile);

fprintf('[MAIN] ndime=%d, nelnd=%d, nelem=%d\n', ndime, nelnd, nelem);
for e = 1:nelem
    fprintf('[MAIN] Element %d conn = ', e);
    disp(conn(:,e)');
end

%% =================== GLOBAL MATRICES ==========================
mglob = GlobMass(ndime,nnode,nelem,nelnd,mate,coor,conn);
kglob = GlobStif(ndime,nnode,nelem,nelnd,mate,coor,conn);
rglob = GlobTrac(ndime,nnode,nelem,nelnd,ntrac,mate,coor,conn,trac);

mpres = mglob;
kpres = kglob;
rpres = rglob;

%% ===================== APPLY BC ===============================
for i = 1:npres
    ir = ndime*(pres(1,i)-1)+pres(2,i);
    for ic = 1:ndime*nnode
        mpres(ir,ic) = 0;
        mpres(ic,ir) = 0;
        kpres(ir,ic) = 0;
        kpres(ic,ir) = 0;
    end
    mpres(ir,ir) = 1;
    rpres(ir)    = pres(3,i);
end

beta1 = mate(5);
beta2 = mate(6);
dt    = mate(7);
nstp  = round(mate(9));

%% =========== FREE-END FACE CENTER NODE已分析：Node 77 ===========
centerNode = 77;
fprintf('\n[INFO] Free-end face center node = %d\n', centerNode);

% 預留記錄空間
uz_history = zeros(nstp,1);
t_history  = (0:nstp-1)' * dt;

%% ===================== INITIAL CONDITIONS ======================
vc = zeros(nnode*ndime,1);
uc = zeros(nnode*ndime,1);

mkpres = mpres + 0.5*beta2*dt*dt*kpres;
ac = mkpres \ (-kpres*uc + rpres);

%% ======================= TIME INTEGRATION ======================
for i = 1:nstp

    an = mkpres \( rpres - kpres*(uc + dt*vc + 0.5*(1-beta2)*dt*dt*ac) );
    vn = (vc + dt*(1-beta1)*ac + dt*beta1*an);
    un = (uc + dt*vc + 0.5*(1-beta2)*dt*dt*ac + 0.5*beta2*dt*dt*an);

    %% -------- 記錄 Free-end 中心節點 Z 位移 --------
    uz_history(i) = un(3*(centerNode-1)+3);

    ac = an;
    vc = vn;
    uc = un;
end

%% ======================= PRINT SUMMARY ==========================
disp('====================================================');
disp('                Simulation Completed');
disp('====================================================');

Ux = uc(1:3:end);
Uy = uc(2:3:end);
Uz = uc(3:3:end);
Umag = sqrt(Ux.^2 + Uy.^2 + Uz.^2);
[maxU, maxNode] = max(Umag);

fprintf('\n[RESULT] Maximum displacement magnitude = %.6e at node %d\n', maxU, maxNode);

fprintf('\n[RESULT] Node-wise displacement (ux, uy, uz):\n');
for n = 1:nnode
    ux = uc(3*(n-1)+1);
    uy = uc(3*(n-1)+2);
    uz = uc(3*(n-1)+3);
    fprintf('Node %3d : %+12.6e  %+12.6e  %+12.6e\n', n, ux, uy, uz);
end

%% ===================== OUTPUT TO FILE ===========================
outfile = 'displacement_result.txt';
fid = fopen(outfile, 'w');
fprintf(fid, 'Node    Ux                  Uy                  Uz\n');
fprintf(fid, '-----------------------------------------------------------\n');

for n = 1:nnode
    ux = uc(3*(n-1)+1);
    uy = uc(3*(n-1)+2);
    uz = uc(3*(n-1)+3);
    fprintf(fid, '%3d  %+16.8e  %+16.8e  %+16.8e\n', n, ux, uy, uz);
end

fclose(fid);
fprintf('\n[RESULT] Displacement output saved to: %s\n', outfile);
fprintf('====================================================\n');

%% ========================= PLOT ================================
figure;
plot(t_history, uz_history, 'LineWidth', 2);
xlabel('Time (s)');
ylabel('Z displacement (m)');
title('Free-end face center node (Node 77) Z displacement vs Time');
grid on;
