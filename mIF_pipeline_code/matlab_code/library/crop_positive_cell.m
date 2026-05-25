close all
clear
clc


grayimgfolder = 'Y:\Longjie\Endometrial Carcinoma\Consolidated image and data_Longjie\grayscale image';

outfolder = 'F:\endometrial project from susan\snapshot of cell';

batchno = {'Batch 2';'Batch 3'};
kitname = {'PDL1';'Tact'};
th_method = 'Moments';
recompute_pos_mask = false;
make_exclusive_mask = false;

poscellmaskcolor = [1 1 1];
negcellmaskcolor = [0.3 0.3 0.3];


% patch_size = [30,30;60,60;100,100;200,200];
patch_size = [200,200];

for i = 2:length(batchno)
    for j = 1:length(kitname)
        imgfolderlist = dir(fullfile(grayimgfolder,batchno{i},kitname{j}));
        imgfolderlist([1 2]) = [];
        for p = 1:length(imgfolderlist)
            tic
            imgprefix = fullfile(imgfolderlist(p).folder,imgfolderlist(p).name);
            profileprefix = strrep(imgprefix,'grayscale image','cell profile');
            cellmaskprefix = fullfile(strrep(imgprefix,'grayscale','combined'),'dapi');
            regionmaskprefix = fullfile(strrep(imgprefix,'grayscale','combined'),'mask');
            
            outprefix = fullfile(outfolder,batchno{i},kitname{j},imgfolderlist(p).name);
            if ~exist(outprefix,'dir')
                mkdir(outprefix)
            end
            
            dapi = imread(fullfile(imgprefix,[imgfolderlist(p).name,'_0.tiff']));
            CH1 = imread(fullfile(imgprefix,[imgfolderlist(p).name,'_1.tiff']));
            CH2 = imread(fullfile(imgprefix,[imgfolderlist(p).name,'_2.tiff']));
            CH3 = imread(fullfile(imgprefix,[imgfolderlist(p).name,'_3.tiff']));
            CH4 = imread(fullfile(imgprefix,[imgfolderlist(p).name,'_4.tiff']));
            
            cellmask = imread(fullfile(cellmaskprefix,[imgfolderlist(p).name,'.png']));
            
            
            imgg = cat(3,dapi,CH1,CH2,CH3,CH4);
            
%             clear dapi CH1 CH2 CH3 CH4
            
            table1 = [];
            table2 = [];
            table3 = [];
            
            if exist(fullfile(profileprefix,[imgfolderlist(p).name,'_cellprofile_center tumor.csv']),'file')
                table1 = readtable(fullfile(profileprefix,[imgfolderlist(p).name,'_cellprofile_center tumor.csv']));
            end
            
            if exist(fullfile(profileprefix,[imgfolderlist(p).name,'_cellprofile_interface.csv']),'file')
                table2 = readtable(fullfile(profileprefix,[imgfolderlist(p).name,'_cellprofile_interface.csv']));
            end
            
            if exist(fullfile(profileprefix,[imgfolderlist(p).name,'_cellprofile_other.csv']),'file')
                table3 = readtable(fullfile(profileprefix,[imgfolderlist(p).name,'_cellprofile_other.csv']));
            end
            
            profiletable = [table1;table2;table3];
            profiletable(:,setdiff(1:16,[2 3 5:3:14])) = [];
            
            
            pos_thres = compute_th(profiletable{:,3:6},th_method);
            
            posmask = cell(4,1);
            
            if ~exist(fullfile(cellmaskprefix,[imgfolderlist(p).name,'_1.png']),'dir') || recompute_pos_mask
                regionmask = imread(fullfile(regionmaskprefix,[imgfolderlist(p).name,'.png']));
                ctmask = cellmask & regionmask==1;
                ifmask = cellmask & regionmask==2;
                ormask = cellmask & regionmask==0;
                
                ctrp = regionprops(ctmask,'PixelIdxList');
                ifrp = regionprops(ifmask,'PixelIdxList');
                orrp = regionprops(ormask,'PixelIdxList');
                
                maskrp = [ctrp;ifrp;orrp];
                
                for q = 1:4
                    idxx = find(profiletable{:,q+2}>pos_thres(q));
                    posmask{q} = false(size(cellmask));
                    for pp = 1:length(idxx)
                        posmask{q}(maskrp(idxx(pp)).PixelIdxList) = true;
                    end
                    imwrite(posmask{q},fullfile(cellmaskprefix,sprintf('%s_%d.png',imgfolderlist(p).name,q)));
                end
                clear ctrp ifrp orrp maskrp
            else
                for q = 1:4
                    posmask{q} = imread(fullfile(cellmaskprefix,sprintf('%s_%d.png',imgfolderlist(p).name,q)));
                end
            end
            
            
            
            
            switch kitname{j}
                case 'PDL1'
                    pheno_list = [1 0 0 0;0 1 0 0;0 0 1 0;0 0 0 1;1 0 1 0;0 1 1 0;0 0 1 1;0 0 0 0];
                    pheno_name = {'CD8 Cell in PDL1 panel';'CD68 Cell in PDL1 panel';'PDL1 Cell in PDL1 panel';'CK Cell in PDL1 panel';...
                        'CD8PDL1 Cell in PDL1 panel';'CD68PDL1 Cell in PDL1 panel';'CKPDL1 Cell in PDL1 panel';'Negative Cell in PDL1 panel'};
                case 'Tact'
                    pheno_list = [1 0 0 0;0 1 0 0;0 0 1 0;0 0 0 1;1 0 1 0;0 1 1 0;1 1 1 0;0 0 0 0];
                    pheno_name = {'Ki67 Cell in Tact panel';'GZMB Cell in Tact panel';'CD3 Cell in Tact panel';'CK Cell in Tact panel';...
                        'Ki67CD3 Cell in Tact panel';'GZMBCD3 Cell in Tact panel';'Ki67GZMBCD3 Cell in Tact panel';'Negative Cell in Tact panel'};
            end
            pheno_list = logical(pheno_list);
            
            for q = 1:size(pheno_list,1)
                
                [~,sorted_idx] = sort(sum(profiletable{:,find(pheno_list(q,:))+2},2),'descend');
                sorted_int = profiletable(sorted_idx,:);
                int_logical = sorted_int{:,3:6}>pos_thres;
                sorted_int(:,3:6) = [];
                
                poscell_idx = find(all(int_logical==pheno_list(q,:),2));
                if length(poscell_idx)<20
                    crop_idx = poscell_idx;
                elseif length(poscell_idx)<2000
                    crop_idx = poscell_idx(randperm(length(poscell_idx),20));
                else
                    crop_idx = poscell_idx([randperm(1000,10),randperm(1000,10)+1000]);
                end
                
                ch_indicator = logical([1,pheno_list(q,:)]);
                
                input_imgg = imgg(:,:,ch_indicator);
                
                poscellmask = cellmask;
                for pp = 1:length(pheno_list(q,:))
                    if pheno_list(q,pp)
                        poscellmask = poscellmask & posmask{pp};
                    elseif make_exclusive_mask
                        poscellmask = poscellmask & ~posmask{pp};
                    end
                end
                poscellboundary = xor(poscellmask,imerode(poscellmask,strel('disk',2)));
                
                negcellmask = xor(cellmask,poscellmask);
                negcellboundary = xor(negcellmask,imerode(negcellmask,strel('square',3)));
                
                co_or = cell(length(crop_idx),size(patch_size,1));
                
                for pp = 1:length(crop_idx)
                    for qq = 1:size(patch_size,1)
                        co_or{pp,qq} = round([sorted_int{crop_idx(pp),:}-0.5*patch_size(qq,:),sorted_int{crop_idx(pp),:}+0.5*patch_size(qq,:)]);
                        co_or{pp,qq}(2) = max(1,co_or{pp,qq}(2));
                        co_or{pp,qq}(4) = min(size(input_imgg,1),co_or{pp,qq}(4));
                        co_or{pp,qq}(1) = max(1,co_or{pp,qq}(1));
                        co_or{pp,qq}(3) = min(size(input_imgg,2),co_or{pp,qq}(3));
                    end
                end
                
                cellpatch = crop_cell_patch(co_or,input_imgg,ch_indicator);
                poscellmaskpatch = crop_cellmask_patch(co_or,poscellmask);
                poscellboundpatch = crop_cellmask_patch(co_or,poscellboundary);
                negcellboundpatch = crop_cellmask_patch(co_or,negcellboundary);
                
                for pp = 1:length(crop_idx)
                    for qq = 1:size(patch_size,1)
                        
                        if make_exclusive_mask
                            pheno_style = 'exclusive';
                        else
                            pheno_style = 'inclusive';
                        end
                        
                        cellpatch_scalebar = insertText(cellpatch{pp,qq},[35,190],'20um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',11);
                        cellpatch_scalebar(180:182,15:55,:) = 255;
                        imwrite(cellpatch_scalebar,fullfile(outprefix,sprintf('%s_%d by %d_%02d_x=%d,y=%d_%s_%s.tiff',...
                            pheno_name{q},patch_size(qq,:),pp,round(sorted_int{crop_idx(pp),:}),imgfolderlist(p).name,pheno_style)))
                        
                        
                        if any(pheno_list(q,:))
                            boundoverlay = imoverlay(cellpatch{pp,qq},poscellboundpatch{pp,qq},poscellmaskcolor);
                            
                            boundoverlay = imoverlay(boundoverlay,negcellboundpatch{pp,qq},negcellmaskcolor);
                        else
                            boundoverlay = imoverlay(cellpatch{pp,qq},poscellboundpatch{pp,qq},negcellmaskcolor);
                        end
                        boundoverlay(180:182,15:55,:) = 255;
                        boundoverlay = insertText(boundoverlay,[35,190],'20um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',11);
                        imwrite(boundoverlay,fullfile(outprefix,sprintf('%s_posneg bound overlay_%d by %d_%02d_x=%d,y=%d_%s_%s.tiff',...
                            pheno_name{q},patch_size(qq,:),pp,round(sorted_int{crop_idx(pp),:}),imgfolderlist(p).name,pheno_style)))
                    end
                end
            end
            toc
        end
    end
end




function cellpatch = crop_cell_patch(co_or,input_imgg,ch_indicator)

ch_color(1,:) = [0 0 1];
ch_color(2,:) = [0 1 0];
ch_color(3,:) = [1 1 0];
ch_color(4,:) = [1 0 0];
ch_color(5,:) = [0 1 1];

color_indicator = find(ch_indicator);

cellpatch = cell(size(co_or));

for i = 1:size(cellpatch,1)
    for j = 1:size(cellpatch,2)
        cellpatch{i,j} = zeros([size(input_imgg(co_or{i,j}(2):co_or{i,j}(4),co_or{i,j}(1):co_or{i,j}(3),1)),3],'uint8');
    end
end

for i = 1:size(cellpatch,1)
    for j = 1:size(cellpatch,2)
        for p = 1:size(input_imgg,3)
            cropped_patch = input_imgg(co_or{i,j}(2):co_or{i,j}(4),co_or{i,j}(1):co_or{i,j}(3),p);
            for q = 1:3
                if ch_color(color_indicator(p),q)
                    cellpatch{i,j}(:,:,q) = cellpatch{i,j}(:,:,q) + cropped_patch;
                end
            end
        end
    end
end

end



function cellmaskpatch = crop_cellmask_patch(co_or,input_mask)

cellmaskpatch = cell(size(co_or));

for i = 1:size(cellmaskpatch,1)
    for j = 1:size(cellmaskpatch,2)
        cellmaskpatch{i,j} = input_mask(co_or{i,j}(2):co_or{i,j}(4),co_or{i,j}(1):co_or{i,j}(3));
    end
end

end



function pos_thres = compute_th(int_mat,th_method)

all_px_int = int_mat;


pos_thres = -ones(1,size(all_px_int,2));
switch th_method
    case 'Moments'
        for i = 1:size(all_px_int,2)
            [hist_data,~] = imhist(all_px_int(:,i)/255);
            pos_thres(i) = compute_moments_th(hist_data);
        end
end

end



function threshold = compute_moments_th(histogram_data)
% input histogram_data must be histogram data of either 8 or 16 bit image
% binary classification, 4 unknowns, 4 moments needed

m0 = 1;
m1 = 0;
m2 = 0;
m3 = 0;

histo = histogram_data/sum(histogram_data(:));

for i = 1:length(histogram_data)
    px_int = i-1;
    m1 = m1 + px_int *histo(i);
    m2 = m2 + px_int^2 * histo(i);
    m3 = m3 + px_int^3 * histo(i);
end

cd = m0 * m2 - m1^2;
c0 = (m1 * m3 - m2^2) / cd;
c1 = (m1 * m2 - m0 * m3) / cd;
z0 = 0.5 * (-c1 - sqrt (c1^2 - 4*c0));
z1 = 0.5 * (-c1 + sqrt (c1^2 - 4*c0));
p0 = (z1 - m1) / (z1 - z0);

sum_hist = 0;
i = 1;
while sum_hist < p0
    sum_hist = sum_hist + histo(i);
    i = i+1;
end
threshold = i-1;

end



