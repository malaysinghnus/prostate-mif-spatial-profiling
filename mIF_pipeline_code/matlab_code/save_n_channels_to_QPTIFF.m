%Sample script by Laurent to save n-channel QPTIFF.

% All rights reserved, Laurent Gole, A*STAR, IMCB-CMPL 2020

% P ='D:\DATA\Vectrapolaris\TEST'
%
% % original QPtiff image
% F1 = [P filesep 'Prostate_1_Scan1.qptiff']
%
tStart_save_qpttiff = tic;
qptiff_name
path_to_qptiff
path_list(i).name

VPIO=VectraPolarisIO(qptiff_name);

% outputpathname = 'D:\DATA\Vectrapolaris\TEST\TOP.qptiff'
outputpathname = [path_to_qptiff filesep 'output' filesep path_list(i).name '_qupath_segmentation.qptiff']


%Need to put additional layer using DAPI_mask into outputpathname file.
%
% P2 = 'D:\DATA\Vectrapolaris\TEST\Analysis_dummyFhandleTest'
% imds = imageDatastore(P2)
%
%
% LIST = imds.Files
% New_im_size = numel(LIST) ;
New_im_size = length(channel_names)+1 ;
%
% for k = 1:New_im_size
% Cname  = strsplit(LIST{k},'_')
% CNAME{k} = strcat(strrep(Cname{end},'.tif',''),'_Proc',num2str(k))
% end
%
for k = 1:length(channel_names)
    CNAME{k} = channel_names{k};
end
CNAME{New_im_size} = 'Nuclei_Segmentation';
% must define the name And color of eACH CHANNELS
Col = round(255.*jet(New_im_size)) ;
for k = 1:New_im_size
    CCOLOR{k} =  [{ strcat(num2str(Col(k,1)),',',num2str(Col(k,2)),',',num2str(Col(k,3))  )} ] ;
end






%% function to append Nchannels at the end of  the existing QPTIFF file ???

Obj = VPIO;



%  numberof subresolution per file:
N_sub_res = numel(Obj.Indexes.Channels{1})-1 ;
% total number of pages for the new image
New_Ntot = ((N_sub_res+1)*New_im_size) +3 ;
% define indexes for each images:
New_idx.Highres = [1:New_im_size] ;
New_idx.Thumbnail = New_im_size+1 ;
for j = 1:New_im_size
    New_idx.Channels{j} = [j,  j+New_im_size+1:New_im_size:((N_sub_res+1)*(New_im_size))+j ] ;
end
New_idx.Overview =New_im_size*(1+N_sub_res)+2 ;
New_idx.Label = New_idx.Overview+1 ;
New_idx.Rres = [New_idx.Thumbnail+1:New_idx.Overview-1] ;


% total number of pages for the orig image:
Old_Ntot =Obj.MetaData.NumPages;
% index of the channel we want to keep ?
Channel_idx = 0;
% always put mask in second position ? all
Replace_idx = Obj.Indexes.Channels{2} ;
%
%
% % really ? bad idea imo
% try
%    for i = 1:New_im_size
%        tic
%     IMG{i} = imread(LIST{i}) ;
%     toc
%    end
% catch
%
% end


% INSTANTIATE THE NEW QPTIFF TIFF OBJECT :
nt = Tiff([outputpathname],'w8');
% instanciating Tiff Object of original image:
t = Tiff(Obj.Filename) ;
% REAL WRITING LOOP :
%FIRST READ THE MASK :


k = 1 ;
for j = 1:New_Ntot
    %     i
    fprintf("Saving QPTiff at level %d\n",j);
    nt.currentDirectory ;
    if j>1
        nt.writeDirectory();
    end
    
    %extract the scan profile information first ;
    if j ==1
        ScanProf = extractBetween(t.getTag('ImageDescription'),'<ScanProfile>','</ScanProfile>','Boundaries','inclusive') ;
        try ScanProf = ScanProf{1} ;
        catch
            ScanProf = '' ;
        end
    end
    
    % find the current K it s working on :
    Cdex= [] ;
    for kk = 1:New_im_size
        Cdex(kk)=ismember(j,[New_idx.Channels{kk}]) ;
    end
    k = find(Cdex==1) ;
    
    
    
    if ismember(j,[New_idx.Channels{:}])
        
        % always take FITC channel of existing image as template ???
        % lets use channel 2 ftm ....
        TmpIndex = Obj.Indexes.Channels{2}((New_idx.Channels{k}==j)) ;
        t.setDirectory(TmpIndex)
        
        %           IMG{k} = imread(LIST{k}) ;
        
        
        
        if(k==New_im_size)
            IMG{k} = DAPI_mask ;
        else
            IDX = VPIO.Indexes.Channels{k}(1);
            fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, k,channel_names{k});
            IMG{k} = VPIO.read(IDX) ;
        end
        
        % this is were i write in my mask i guess:
        Rfacotr = 1/2.^(find(New_idx.Channels{k}==j)-1) ;
        if max( IMG{k}(:))==1
            tmpimg = 255.*(imresize(IMG{k},( Rfacotr))) ;
        else
            tmpimg = (imresize(IMG{k},( Rfacotr))) ;
        end
    end
    
    
    
    
    
    if ismember(j,New_idx.Thumbnail)
        t.setDirectory(Obj.Indexes.ThumbIndex)
        tmpimg = read(t);
    end
    if ismember(j,New_idx.Overview)
        t.setDirectory(Obj.Indexes.OverviewIndex)
        tmpimg = read(t);
    end
    if ismember(j,New_idx.Label)
        t.setDirectory(Obj.Indexes.LabelIndex)
        tmpimg = read(t);
    end
    
    % FOR THE METADATA WRITINGS
    tagstruct = t.getTagNames ;
    % copy all the tags from existing qptiff file to new tiff file
    % apparnetly need to set the photometric tag first
    setTag(nt,'Photometric',t.getTag('Photometric'))
    for ts = 1:numel(tagstruct)
        try
            nt.setTag(tagstruct{ts}, t.getTag(tagstruct{ts}));
        catch
        end
    end
    
    % insert the scanprofile info inside the first new channel image
    if j ==1
        STR = nt.getTag('ImageDescription');
        STR =     insertBefore(STR,'<ValidationCode>',ScanProf);
        nt.setTag('ImageDescription',STR)
    end
    
    
    
    if ismember(j,[New_idx.Channels{:}])
        STR = nt.getTag('ImageDescription') ;
        STR =replaceBetween(STR,['<Name>'],['</Name>'],CNAME{k}) ;
        STR =replaceBetween(STR,['<Color>'],['</Color>'],CCOLOR{k}) ;
        nt.setTag('ImageDescription',STR);
    end
    
    nt.currentDirectory;
    if  isa(tmpimg,'uint8')
        nt.write(tmpimg);
    else
        tmpimg = uint8(tmpimg) ;
        nt.write(tmpimg);
    end
    
end

% close the old and new QPTIFF files
nt.close()
t.close()


tEnd_region_prop = toc(tStart_save_qpttiff);
fprintf('Time taken to compute feature  %d hours %d minutes and %2.2f seconds \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
