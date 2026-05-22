folders = dir('*_*');
masterroot = cd;

for i = 1:length(folders)
    cd(masterroot)
    folderlocation = [masterroot,'\',folders(i).name];
    filename = [folders(i).name,'_extract.mat'];
    [F_full,jason] = AutoCalcium(folderlocation);
    save(filename,"F_full","jason");
    notification = [num2str(i),'/',num2str(length(folders)),'done'];
    disp(notification)
    % [F_full_cor,F_dff,cc,spk,spk_th,waveform_para,Active_neurons] = Autoprocessing(F_full);
    % filename2 = [folders(i).name,'.mat'];
    % save(filename2,"F_full","F_full_cor","F_dff","cc","spk","spk_th","waveform_para","Active_neurons","jason");
end

%%
files = dir("*extract.mat");
fit_limit = 3;

for i = 1:length(files)
    load(files(i).name);
    [F_full_cor,F_dff,cc,spk,spk_th,waveform_para,Active_neurons] = Autoprocessing(F_full,fit_limit);
    filename2 = [files(i).name,'.mat'];
    save(filename2,"F_full","F_full_cor","F_dff","cc","spk","spk_th","waveform_para","Active_neurons","jason");
end

%% Region growth segementation + extraction
function [F_full,jason] = AutoCalcium(folderlocation)
cd(folderlocation)
%% Read/stack files
files = dir('*Z001.tif');
% Img = imread(files(1).name);
% Img = im2double(Img);

num_images = length(files);
Astack = [];
for k = 1:num_images
    A = imread(files(k).name);
    A = im2double(A);
    Astack = cat(3,Astack,A);
end
Amax = max(Astack,[],3);

%% creat seeds
% tophat filter
se = strel('disk',3);
tophatFiltered = imtophat(Amax,se);
contrastAdjusted = imadjust(tophatFiltered);
% figure();imshow(contrastAdjusted)

%histogram based threshold estimation -> used to zeros out background
[Hi,Xi] = hist(double(contrastAdjusted(:)),100);%assume higher  = cells
cumh = cumsum(Hi);
Ni = cumh/max(cumh);
thi = Xi(find(Ni>=0.95));
Ith = contrastAdjusted;
Ith(contrastAdjusted<thi(1)) = 0;

%% local maxmium initial seeds
TF1 = islocalmax(Ith,1,'MinProminence',0.01,'FlatSelection','center');
TF2 = islocalmax(Ith,2,'MinProminence',0.01,'FlatSelection','center');
TF = TF1.*TF2;
%imshow(TF)
index_lmax = find(TF(:) == 1);
[pixel_size_m,pixel_size_n] = size(Amax);

[seed_row,seed_col] = ind2sub([pixel_size_m pixel_size_n],index_lmax);
num_seed = length(index_lmax);
dynamic_seed = zeros(num_seed,num_images);
for i = 1:num_seed
    dynamic_seed(i,:) = Astack(seed_row(i),seed_col(i),:);
end
% diagnal filter
% filter_diag = diag(1:1:num_seed);
% for i = 1:num_seed-1
%     filter_diag(i+1,1:(i+1)) = 1;
% end

%% Region growth - intensity
final_mask = zeros(pixel_size_m,pixel_size_n);
for i = 1:num_seed
    seed_l = seed_row(i);
    seed_m = seed_col(i);
    skip_list = 0;
    if final_mask(seed_l,seed_m) == 0
        if ismember(seed_l*seed_m,skip_list) == 0
            seed_mean = contrastAdjusted(seed_l,seed_m);
            seed_mask = zeros(pixel_size_m,pixel_size_n);
            seed_mask(seed_l,seed_m) = 1;
            P = imdilate(seed_mask, strel('disk', 1));
            B = P.*~seed_mask;
            B = B.*~final_mask;
            index_merge = find(B(:) == 1);
            merge_fail = 0;
            switch_merge = 1;
            while switch_merge == 1
                for k = 1:length(index_merge)
                    [merge_row,merge_col] = ind2sub([pixel_size_m pixel_size_n],index_merge(k));
                    merge_mean = contrastAdjusted(merge_row,merge_col);
                    if abs(merge_mean/seed_mean-1) < 0.25 %growing th
                        seed_mask(merge_row,merge_col) = 1;
                        seed_mean = sum(contrastAdjusted.*seed_mask,"all")/sum(seed_mask,"all");
                        if ismember(index_merge(k),index_lmax) == 1
                            skip_list = [skip_list;index_merge(k)];
                        end
                    else
                        merge_fail = merge_fail + 1;
                    end
                end
                if sum(seed_mask,'all') <= 200
                    if merge_fail ~= length(index_merge)
                        switch_merge = 1;
                        seed_mask = imfill(seed_mask,"holes");
                        P = imdilate(seed_mask, strel('disk', 1));
                        B = P.*~seed_mask;
                        B = B.*~final_mask;
                        index_merge = find(B(:) == 1);
                        merge_fail = 0;
                    else
                        switch_merge = 0;
                    end
                else
                    switch_merge = 0;
                end
            end
            seed_mask = imfill(seed_mask,"holes");
            seed_mask = bwareaopen(seed_mask,10);
            final_mask = final_mask + seed_mask.*i;
        end
    end
end
% final_mask = imerode(final_mask,strel('disk', 1));
% final_mask = imdilate(final_mask, strel('disk', 1));

% rgb = label2rgb(final_mask,'jet',[.5 .5 .5]);
% figure();imshow(rgb)
%% Extracting traces
A_full = reshape(Astack,[pixel_size_m*pixel_size_n,num_images]);
list_mask = unique(final_mask);
num_cells = length(unique(final_mask)) - 1;
F_full = zeros(num_cells,num_images);
for i = 1:num_cells
    index_temp = find(final_mask(:) == list_mask(i+1));
    num_index = length(index_temp);
    dynamic_pixel = zeros(num_index,num_images);
    for k = 1:num_index
        dynamic_pixel(k,:) = A_full(index_temp(k),:);
    end
    F_full(i,:) = mean(dynamic_pixel,1);
end
%% Mask infos
jason = regionprops(final_mask,'Area','Centroid');
jason(find(vertcat(jason.Area) == 0)) = [];
end

%%post processing
function [F_full_cor,F_dff,cc,spk,spk_th,waveform_para,Active_neurons] = Autoprocessing(F_full,fit_limit)
%% Correction for photobleaching
[num_cells,num_images] = size(F_full);
F_full_cor = zeros(num_cells,num_images);
for i = 1:num_cells
    ROIp = F_full(i,:);
    x = 1:1:num_images;
    ft = fittype('a*exp(-b*t) + c','indep','t');
    Int_min = min(ROIp,[],'all');
    try
        mdl{i} = fit(x',ROIp',ft,'start',[Int_min-10^(-fit_limit),10^(-fit_limit),Int_min+10^(-fit_limit)]);%[Int_min-0.00001,0.001,Int_min+0.00001]
    %plot(mdl,x',ROIp')
    catch
        fit_limit_2 = fit_limit + 20;
        mdl{i} = fit(x',ROIp',ft,'start',[Int_min-10^(-fit_limit_2),10^(-fit_limit_2),Int_min+10^(-fit_limit_2)]);
    end

    for k = 1:num_images
        bleach_cor = (mdl{i}.a + mdl{i}.c)/mdl{i}(k);
        F_full_cor(i,k) = F_full(i,k)*bleach_cor;
    end
end
%% df/f0
F_dff = zeros(num_cells,num_images);
for i = 1:num_cells
    ROIp = F_full_cor(i,:);
    f0 = prctile(ROIp,8);
    ROIp = (ROIp-f0)./f0;
    F_dff(i,:) = ROIp;
end
%% deconvolution
cc = zeros(num_cells,num_images);
spk = zeros(num_cells,num_images);
for i = 1:num_cells
    ROIp = F_dff(i,:);
    spkmin = 0.5*GetSn(ROIp);
    lam = choose_lambda(exp(-1/(20*0.5)),GetSn(ROIp),0.99); % Fz = 20
    [cc(i,:),spk(i,:),~] = deconvolveCa(ROIp,'ar1','method','thresholded','optimize_pars',true,'maxIter',20,...
                                    'window',150,'lambda',lam,'smin',spkmin);
end
%% spike th
spk_th = spk;
spk_th(find(spk < 0.001)) = 0;
spk_th(find(spk_th > 0)) = 1;
%% mean fire rate, Hz, per cell
waveform_para = zeros(num_cells,5);
timelength = 300;
MFR = sum(spk_th,2)/(timelength);
waveform_para(:,1) = MFR;
%% active neurons, %, TH = 5 spikes/min
spk_th_cell = sum(spk_th,2);
spk_th_cell(find(spk_th_cell < 5*(timelength/60))) = 0;
spk_th_cell(find(spk_th_cell > 0)) = 1;
Active_neurons = sum(spk_th_cell,'all')/height(spk_th_cell);
%% Waveform
for i = 1:num_cells
    %rise time
    waveform_para(i,2) = mean(risetime(cc(i,:),20),'all');
    %fall time
    waveform_para(i,3) = mean(falltime(cc(i,:),20),'all');
    %pulsewidth
    waveform_para(i,4) = mean(pulsewidth(cc(i,:),20),'all');        
    %amptitute
    waveform_para(i,5) = mean(cc(i,find(spk_th(i,:) == 1)),"all");
end
end