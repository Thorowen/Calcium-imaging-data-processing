function wL= Fluo4trace_autoseg
filename = 'pending.tif';
% import data
info = imfinfo(filename);
num_images = numel(info);
Astack = [];
for k = 1:num_images
    A = imread(filename, k);
    A = rgb2gray(A);%grayscale
    Astack = cat(3,Astack,A);
end

% files = dir('*.tif');
% num_images = length(files);
% Astack = [];
% for i = 1:num_images
%     A = imread(files(i).name);
%     A = rgb2gray(A);
%     Astack = cat(3,Astack,A);
% end

% select the pixels with maximum value among each frame
Amax = max(Astack,[],3);

str = 'N';
while str == 'N'
    beep
    prompt = 'The: ';
    the = input(prompt);
    prompt = 'Mag: ';
    mag = input(prompt);
    prompt = 'Erode: ';
    erode = input(prompt);
    wL = Autoseg(Amax,mag,the,erode);
    uni_element = unique(wL);
    num = length(uni_element)-1;
    mask = wL>0;
    watmask_perim = bwperim(mask);
    overlay = imoverlay(Amax, watmask_perim, [1 1 1]);
    figure();imagesc(overlay),title(['Num: ' num2str(num)]);
    pause
    
    prompt = 'Accept the segmentation? Y/N [Y]: ';
    str = input(prompt,'s');
    if isempty(str)
        str = 'Y';
    end
end
% load handel
% sound(y,Fs)
beep
end
