clear all; close all; clc;
% My goal is to obtain the function, or perhaps just model it, 
% RW(u,v)=\sum_{i=1}^{d(u,v)} g(x_i)*f_i(u,v)
% Rotation
% Create rotation matrix
theta = 30; % to rotate
R = [cosd(theta) -sind(theta); sind(theta) cosd(theta)];
% Scaling
S=[1 0; 0 2];
%Elliptic function
mu=[1,-2]';
S=R*(S*S')*R';
% mesh grid
x = -5:0.05:5;
y = 10:-0.05:-10;
[X,Y] = meshgrid(x,y);
% Get the vals
vals=zeros(size(X));
for i=1:size(vals,1)
    for j=1:size(vals,2)
        vals(i,j)=mvnpdf([X(i,j);Y(i,j)], mu, S);
    end
end
% % % % % % hello Retinotropic risotto bcalanaca
% % % % % imshow(vals,[])
% % % % % colorbar;
% % % % % colormap(jet(256));

% Let us generate the orbital
f=10; w= 2*pi*f; %orbital frequency
Fs=1000;
T=10;
t=0:(1/Fs):T-((1/Fs));
angle=w*t;
orbital_radius=2;
myxorb = orbital_radius * cos(angle);
myyorb = orbital_radius * sin(angle);

% Let us generate the linear
myxlin=myxorb;
myylin=zeros(size(myxlin));

% Let us generate the blink
myxblink=double(myxorb>=0);
myxblink(myxblink==1)=1;
myxblink(myxblink==0)=-2;
myyblink=zeros(size(myxblink));

myx=myxlin; % options; orbital: myxorb, linear: myxlin, blink: myxblink
myy=myylin; % options; orbital: myyorb, linear: myylin, blink: myyblink
mysignal = zeros(size(t));
for i=1:length(t)
    [~,indx]=min(abs(x-myx(i)));
    [~,indy]=min(abs(y-myy(i)));
    mysignal(i)=vals(indy,indx);
end

fx=fft(mysignal);
L=length(t);
freq_vals=Fs/L*(0:L-1);
max_freq = 32; % According to Fig. 2 of Gordon 2019 paper. At most=Fs/2.
freq_inds=freq_vals<=max_freq; 

figure(3),
subplot(1,2,1)
plot(t,mysignal)
title("Signal Observed")
xlabel("t (sec)")
ylabel("Cortical Amplitude")
subplot(1,2,2)
plot(freq_vals(freq_inds),abs(fx(freq_inds)),"LineWidth",3)
title("Complex Magnitude of fft Spectrum")
xlabel("f (Hz)")
ylabel("|fx|")

for i=1:length(t)
    [~,indx]=min(abs(x-myx(i)));
    [~,indy]=min(abs(y-myy(i)));

    vals_temp = vals; 
    vals_temp = vals_temp - min(vals_temp(:));
    vals_temp = vals_temp / max(vals_temp(:));
    vals_temp = floor(vals_temp*255);
    jetRGB=ind2rgb(vals_temp,jet(256));
    jetRGB = insertMarker(jetRGB,[indx,indy],"x",MarkerColor="red",Size=2);
    figure(1),
    imshow(jetRGB)

    vals_dummy = vals;
    vals_dummy(indy,indx)=max(vals(:));
    figure(2),
    imshow(vals_dummy,[])

    drawnow
end