%files = dir("*.mat.mat");
GSI_list = zeros(length(files),1);

for i = 1:length(files)
    load(files(i).name,"spk_th");
    Instan_phase = Instanphase_calculation(spk_th);
    phase_syn_index_matrix = PSImatrix(Instan_phase);
    [GSI,GSI_V] = GSI_calculation(Instan_phase,phase_syn_index_matrix,10);
    filename = [files(i).name,'_GSI.mat'];
    save(filename,"Instan_phase","phase_syn_index_matrix","GSI","GSI_V");
    GSI_list(i,1) = GSI;
    notification = [num2str(i),'/',num2str(length(files)),'done'];
    disp(notification)
end

%% time varying instantaneous phase
function Instan_phase = Instanphase_calculation(spk_th)
[num_cells,num_images] = size(spk_th);
Instan_phase = zeros(num_cells,num_images);

for i = 1:num_cells
    Spk = spk_th(i,:);
    num_spks = sum(Spk);
    index_spks = find(Spk == 1);
    Instan_phase_temp = zeros(1,num_images);
    for l = 1:(num_spks-1)
        num_start = index_spks(l);
        num_end = index_spks(l+1);
        for k = num_start:num_end
            Instan_phase_temp(k) = 2*pi*(l + (k - num_start)/(num_end - num_start));
        end
    end
    Instan_phase(i,:) = Instan_phase_temp;
end
end
%% GSI
function [GSI,GSI_V] = GSI_calculation(Instan_phase,phase_syn_index_matrix,itter)

[num_cells,num_images] = size(Instan_phase);

Surro_file = zeros(num_cells,num_images,itter);

parfor i = 1:num_cells
    zM = IAAFTsur(Instan_phase(i,:),itter);
    for l = 1:itter
        Surro_file(i,:,l) = zM(:,l)';
    end
end

R_surro = zeros(num_cells,itter);
for i = 1:itter
    Surro_temp = Surro_file(:,:,i);
    % Surro_matrix = corrcoef(Surro_temp');
    Surro_matrix = PSImatrix(Surro_temp);
    e = eig(Surro_matrix);
    R_surro(:,1) = e;
end

Mean_R_surro = mean(R_surro,2);
Std_R_surro = std(R_surro,0,2);

v = eig(phase_syn_index_matrix);
GSI_V = zeros(length(v),1);
for i = 1:length(v)
    if v(i) > Mean_R_surro(i,1) + 3*Std_R_surro(i,1) %k = 2, p = 0.01; k = 3, p = 0.001
        GSI_V(i) = (v(i)-Mean_R_surro(i,1))/(num_cells-Mean_R_surro(i,1));
    else
        GSI_V(i) = 0;
    end
end

GSI = max(GSI_V);
end

%% circular variance
function phase_syn_index_matrix = PSImatrix(Instan_phase)
[num_cells,num_images] = size(Instan_phase);
phase_syn_index_matrix = zeros(num_cells,num_cells);
for i = 1:num_cells
    for j = 1:num_cells
        Instan_phase_i = Instan_phase(i,:);
        Instan_phase_j = Instan_phase(j,:);
        phase_difference = zeros(1,num_images);
        for k = 1:num_images
            phase_difference(1,k) = mod(abs(Instan_phase_i(1,k) - Instan_phase_j(1,k)),2*pi);
        end
        phase_syn_cos = mean(cos(phase_difference));
        phase_syn_sin = mean(sin(phase_difference));
        phase_syn_index = sqrt(phase_syn_cos^2 + phase_syn_sin^2);
        phase_syn_index_matrix(i,j) = phase_syn_index;
    end
end
end
