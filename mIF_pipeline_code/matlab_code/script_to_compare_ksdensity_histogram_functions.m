%Script to compare ksdensity and histogram function.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


clear;  close all; clc;

I = imread('pout.tif');
figure(1);
subplot(2,1,1);
h=histogram(I(:),'Normalization','pdf'); hold on;


xlabel('Pixel Intensity');
ylabel('Normalized Count');



xi = 74:223;
[f,xi] = ksdensity(I(:),xi); 
% figure(2); 
subplot(2,1,2);
plot(xi,f);  hold on; 
plot(h.BinEdges(2:76),h.Values); 
legend({'ksdensity';'histogram'});
xlabel('Pixel Intensity');
ylabel('Normalized Count and Kdensity');

% figure(3);  histogram(x,'BinE'
% h = hi






