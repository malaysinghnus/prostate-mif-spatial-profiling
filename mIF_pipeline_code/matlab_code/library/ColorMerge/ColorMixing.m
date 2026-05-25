%Demo script to present usage of  funcFuseImage () Function by ONG Kok Haur 
clear all;close all;clc;


c1 = imread('C1-08_SP26_002_04_PB02433_component_data.tif');
c2 = imread('C2-08_SP26_002_04_PB02433_component_data.tif');
c3 = imread('C3-08_SP26_002_04_PB02433_component_data.tif');
c4 = imread('C4-08_SP26_002_04_PB02433_component_data.tif');
c5 = imread('C5-08_SP26_002_04_PB02433_component_data.tif');
c6 = imread('C6-08_SP26_002_04_PB02433_component_data.tif');
c7 = imread('C7-08_SP26_002_04_PB02433_component_data.tif');
imblack = zeros(size(c1));


% Color refer from FIJI
% imc1 = cat(3, c1, imblack, imblack); %Red
% imc2 = cat(3, imblack, c2, imblack); %Green
% imc3 = cat(3, imblack, imblack, c3); %Blue
% imc4 = cat(3, c4, c4, c4); %Grey
% imc5 = cat(3, imblack, c5, c5); %cyan
% imc6 = cat(3, c6, imblack, c6); %Magenta
% imc7 = cat(3, c7, c7, imblack); %Yellow

%Color code refer from PerkinElmer 7 Color
imc1 = cat(3, c1.*(63/255), c1.*(72/255), c1.*(204/255)); %Dark Blue
imc2 = cat(3, imblack, c2.*(162/255), c2.*(232/255)); %Light blue
imc3 = cat(3, c3.*(128/255), imblack, c3); %Purple
imc4 = cat(3, c4, imblack, imblack); %Red
imc5 = cat(3, c5, c5, imblack); %Yellow
imc6 = cat(3, imblack, c6, imblack); %Green
imc7 = cat(3, c7, c7.*(128/255), c7.*(64/255)); %Yellow


% Alpha = 0.6;
% vis1 = funcFuseImage(imc2, imc1, Alpha);
% figure(101);imshow(vis1);
% vis2 = funcFuseImage(imc3, vis1, Alpha);
% figure(102);imshow(vis2);
% vis3 = funcFuseImage(imc4, vis2, Alpha);
% figure(103);imshow(vis3);
% vis4 = funcFuseImage(imc5, vis3, Alpha);
% figure(104);imshow(vis4);
% vis5 = funcFuseImage(imc6, vis4, Alpha);
% figure(105);imshow(vis5);
% vis6 = funcFuseImage(imc7, vis5, Alpha);
% figure(106);imshow(vis6);


vis1 = funcFuseImage(imc2, imc1, 0.5);
figure(101);imshow(vis1);
vis2 = funcFuseImage(imc3, vis1, 0.7);
figure(102);imshow(vis2);
vis3 = funcFuseImage(imc4, vis2, 0.3);
figure(103);imshow(vis3);
vis4 = funcFuseImage(imc5, vis3, 0.4);
figure(104);imshow(vis4);
vis5 = funcFuseImage(imc6, vis4, 0.35);
figure(105);imshow(vis5);
vis6 = funcFuseImage(imc7, vis5, 0.3);
figure(106);imshow(vis6);


imsave = cat(3, imadjust(vis6(:,:,1)), imadjust(vis6(:,:,2)), imadjust(vis6(:,:,3)));
imwrite(imsave, 'PE_ColorMix_08_SP26_002_04_PB02433.tif');