function [ndime,nnode,nelem,nelnd,npres,ntrac,mate,coor,conn,pres,trac] = ReadInput6(infile)

% === Read whole file ===
cellarray = textscan(infile,'%s','Delimiter',{' ','\t','\n'});
data = cellarray{1};

%% ===== PARAMETER =====
i_dim = find(strcmp(data,'num-dim:'),1);
ndime = str2double(data{i_dim+1});

%% ===== MATERIAL =====
mate = zeros(9,1);

mate(1) = str2double(data{find(strcmp(data,'b-plane-stain:'),1)+1});
mate(2) = str2double(data{find(strcmp(data,'young''s-modulus:'),1)+1});
mate(3) = str2double(data{find(strcmp(data,'poisson''s-ratio:'),1)+1});
mate(4) = str2double(data{find(strcmp(data,'density:'),1)+1});
mate(5) = str2double(data{find(strcmp(data,'beta1:'),1)+1});
mate(6) = str2double(data{find(strcmp(data,'beta2:'),1)+1});
mate(7) = str2double(data{find(strcmp(data,'dt:'),1)+1});
mate(8) = str2double(data{find(strcmp(data,'t-total:'),1)+1});
mate(9) = str2double(data{find(strcmp(data,'nstp:'),1)+1});

%% ===== NODE BLOCK =====
i_node = find(strcmp(data,'num-node:'),1);
nnode = str2double(data{i_node+1});

i_coord = find(strcmp(data,'nodal-coord:'),1);
idx = i_coord + 1;

coor = zeros(ndime,nnode);

for p = 1:nnode
    for d = 1:ndime
        coor(d,p) = str2double(data{idx});
        idx = idx + 1;
    end
end

%% ===== ELEMENT BLOCK =====
i_elem = find(strcmp(data,'num-elem:'),1);
nelem = str2double(data{i_elem+1});

i_nelnd = find(strcmp(data,'num-elem-node:'),1);
nelnd = str2double(data{i_nelnd+1});

i_conn = find(strcmp(data,'elem-conn:'),1);
idx = i_conn + 1;

conn = zeros(nelnd,nelem);

for e = 1:nelem
    for a = 1:nelnd
        conn(a,e) = str2double(data{idx});
        idx = idx + 1;
    end
end

%% ===== PRESCRIBED DISP =====
i_pres = find(strcmp(data,'num-prescribed-disp:'),1);
npres = str2double(data{i_pres+1});

i_pdata = find(strcmp(data,'node#-dof#-disp:'),1);
idx = i_pdata + 1;

pres = zeros(3,npres);

for k = 1:npres
    pres(1,k) = str2double(data{idx});
    pres(2,k) = str2double(data{idx+1});
    pres(3,k) = str2double(data{idx+2});
    idx = idx + 3;
end

%% ===== TRACTION =====
i_trac = find(strcmp(data,'num-prescribed-trac:'),1);
ntrac = str2double(data{i_trac+1});

if ntrac == 0
    trac = [];
else
    i_tdata = find(strcmp(data,'elem#-face#-trac:'),1);
    idx = i_tdata + 1;

    trac = zeros(2+ndime,ntrac);

    for k = 1:ntrac
        for s = 1:(2+ndime)
            trac(s,k) = str2double(data{idx});
            idx = idx + 1;
        end
    end
end

fclose(infile);
end
