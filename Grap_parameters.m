%% waveform
files = dir("*.mat.mat");
waveform_data = zeros(length(files),5);

for i = 1:length(files)
    filename = files(i).name;
    load(filename,"waveform_para");
    waveform_para = mean(waveform_para,1,"omitnan");
    waveform_data(i,:) = waveform_para;
end
%% AN
files = dir("*mat.mat");
AN_list = zeros(length(files),2);

for i = 1:length(files)
    load(files(i).name,"waveform_para","Active_neurons");
    [num_cells,~] = size(waveform_para);
    AN_list(i,1) = num_cells;
    AN_list(i,2) = Active_neurons;
end
%% num_cluster
files_order = dir("*order.mat");
num_cluster_list = zeros(length(files_order),1);

for i = 1:length(files_order)
    load(files_order(i).name,"index_cluster_list_or");
    num_cluster = length(unique(index_cluster_list_or));
    num_cluster_list(i,1) = num_cluster;
end
%% Qw, GSI
files_GSI = dir("*GSI.mat");
files_order = dir("*order.mat");
Qw_list = zeros(length(files_GSI),1);
GSI_list = zeros(length(files_GSI),1);

for k = 1:length(files_GSI)
    load(files_GSI(k).name,"phase_syn_index_matrix");
    load(files_order(k).name,"index_cluster_list_or");
    load(files_GSI(k).name,"GSI");

    R = phase_syn_index_matrix; %corrcoef(cc');
    [num_cells,~] = size(R);
    Lw = sum(R,"all");
    Lw = (Lw - num_cells)/2;
    
    Qw = 0;
    itter = 0;
    for i = 1:num_cells
        for j = i:num_cells
            if i ~= j && index_cluster_list_or(i,1) == index_cluster_list_or(j,1)
                Kw_i = sum(R(i,:),"all") - 1;
                kw_j = sum(R(j,:),"all") - 1;
                Qw = Qw + (R(i,j) - (Kw_i*kw_j)/Lw);
                itter = itter + 1;
            end
        end
    end
    Qw = Qw/Lw;
    Qw_list(k,1) = Qw;
    GSI_list(k,1) = GSI;
end
%% Cw, Ew
files_GSI = dir("*GSI.mat");
files = dir("*.mat.mat");
Cw_list = zeros(length(files_GSI),1);
Ew_list = zeros(length(files_GSI),1);
% Ew_loc_list = zeros(length(files_GSI),1);

for k = 1:length(files_GSI)
    A = load(files(k).name,"jason");
    B = load(files_GSI(k).name,"phase_syn_index_matrix");
    jason = A.jason;
    phase_syn_index_matrix = B.phase_syn_index_matrix;

    % weighted node degreee
    R = phase_syn_index_matrix;
    kw = sum(R,2);
    [num_cells,~] = size(R);
    
    % weighted clustering coefficient
    Cw = 0;
    for i = 1:num_cells
        tw = 0;
        for j = 1:num_cells
            if j ~= i
                for h = 1:num_cells
                    if h ~= i & h ~= j
                        tw_temp = (R(i,j)*R(i,h)*R(j,h))^(1/3);
                        tw = tw + tw_temp;
                    end
                end
            end
        end
        tw = tw / 2;
        Cw_temp = 2 * tw / (kw(i,1)*(kw(i,1)-1));
        Cw = Cw + Cw_temp;
    end
    Cw = Cw_temp/num_cells;
    
    
    % weighted Gloabal efficency
    jason(find(vertcat(jason.Area) == 0)) = [];
    num_cells = length(jason);
    R = phase_syn_index_matrix;
    Ew = 0;
    for i = 1:num_cells
        dw_ij = 0;
        for j = 1:num_cells
            if i ~= j
                coor_i = jason(i).Centroid;
                coor_j = jason(j).Centroid;
                d_ij = norm(coor_i - coor_j);
                d_ij = d_ij*R(i,j);
                dw_ij = dw_ij + d_ij^(-1);
            end
        end
        dw_ij = dw_ij/(num_cells-1);
        Ew = Ew + dw_ij;
    end
    Ew = Ew/num_cells;

    Cw_list(k,1) = Cw;
    Ew_list(k,1) = Ew;
end
%%
clearvars -except files waveform_data AN_list num_cluster_list Qw_list GSI_list Cw_list Ew_list