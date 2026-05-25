%Function to custom fill hole function to fill holes on image sides
% INPUT: -
% BW: Binary Image
% options:  'edge' or 'corner' change the way the padding around the image is done for filling holes
% OUTPUT: 
% BW: Binary Image
% Laurent GOLE, AIMAGINOSTIC PTE LTD ®, AllRightsReserved © 2019

function  BW = customfillholes(BW,options)

switch options
    case 'edges'
        bw_a = padarray(BW,[1 0],1,'pre');
        bw_b = padarray(BW,[0 1],1,'pre');
        bw_c = padarray(BW,[1 0],1,'post');
        bw_d = padarray(BW,[0 1],1,'post');
        bw_a_filled = imfill(bw_a,'holes');
        bw_b_filled = imfill(bw_b,'holes');
        bw_c_filled = imfill(bw_c,'holes');
        bw_d_filled = imfill(bw_d,'holes');
        bw_a_filled = bw_a_filled(2:end,:);
        bw_b_filled = bw_b_filled(:,2:end);
        bw_c_filled = bw_c_filled(1:end-1,:);
        bw_d_filled = bw_d_filled(:,1:end-1);
        BW = bw_a_filled | bw_b_filled | bw_c_filled | bw_d_filled;
        
    case 'corners'
        bw_a = padarray(BW,[1 1],1,'pre');
        bw_b = padarray(padarray(BW,[1 0],1,'pre'),[0 1],1,'post');
        bw_c = padarray(BW,[1 1],1,'post');
        bw_d = padarray(padarray(BW,[1 0],1,'post'),[0 1],1,'pre');
        bw_a_filled = imfill(bw_a,'holes');
        bw_b_filled = imfill(bw_b,'holes');
        bw_c_filled = imfill(bw_c,'holes');
        bw_d_filled = imfill(bw_d,'holes');
        bw_a_filled = bw_a_filled(2:end,2:end);
        bw_b_filled = bw_b_filled(2:end,1:end-1);
        bw_c_filled = bw_c_filled(1:end-1,1:end-1);
        bw_d_filled = bw_d_filled(1:end-1,2:end);
        BW = bw_a_filled | bw_b_filled | bw_c_filled | bw_d_filled;
end