clear all; close all; clc;
Fs=100; % sampling frequency in Hz
T=10; % This value is critical as it determines the frequency resolution which in turn determines whether the desired frequencies are hit.
t=0:(1/Fs):(T-1/Fs); % discretized time samples
L=length(t);
freq_vals=Fs/L*(0:L-1);
max_freq = 32; % According to Fig. 2 of Gordon 2019 paper. At most=Fs/2.
freq_inds=freq_vals<=max_freq; 
%freq_inds(1)=0; %exclude DC
f1=1.3;
f2=10;
noise_power=0.25;

x=sin(2*pi*f1*t);
noise_x=sqrt(noise_power)*randn(1,length(x));
x=x+noise_x;
y=2*sin(2*pi*f2*t);
noise_y=sqrt(noise_power)*randn(1,length(x));
y=y+noise_y;

m1=3*x; % model1=m1=3X, as in the Gordon 2019 paper
m2=x; m2(m2<0)=0; % model2=m2=Rec(X), as in the Gordon 2019 paper
m3=x; m3(m3<0)=0; m3=m3+0.5*y; % model3=m3=Rec(X)+0.5Y, as in the Gordon 2019 paper
m4=(x+0.2).*(y+0.4); % model4=m4=(X+0.2)*(Y+0.4), as in the Gordon 2019 paper
temp=x; temp(temp<0)=0; 
m5=temp; temp=y; temp(temp<0)=0; 
m5=m5.*temp; % model5=m5=Rec(X)*Rec(Y), as in the Gordon 2019 paper
m5b=m5+temp; % model5=m5=Rec(X)+Rec(Y), as in the Gordon 2019 paper

m6=x.*y; m6(m6<0)=0; % model6=m6=Rec(XY), as in the Gordon 2019 paper
temp=x; temp(temp<0)=-1; temp(temp>=0)=1; m7=temp; temp=y; temp(temp<0)=-1; temp(temp>=0)=1; 
m7=m7+temp; % model7=m7=Sq(X)+Sq(y), as in the Gordon 2019 paper (Sq: square wave)
temp=x; temp(temp<0)=-1; temp(temp>=0)=1; m8=temp; temp=y; temp(temp<0)=-1; temp(temp>=0)=1; 
m8=m8.*temp; % model8=m8=Sq(X)*Sq(y), as in the Gordon 2019 paper (Sq: square wave)
m9=exp((x+y))./(1+exp((x+y))); % model9=m9=e^{(X+Y)^2}/(1+e^{(X+Y)^2}), as in the Gordon 2019 paper
m9b = exp((x-y))./(exp((x-y))+1);%e^(X-Y) / (e^(X-Y) + 1)


%----------------
rvx=x; rvx(rvx<0)=0.01*rvx(rvx<0);
rvy=y; rvy(rvy<0)=0.01*rvy(rvy<0);
rvxy=x.*y; rvxy(rvxy<0)=0.01*rvxy(rvxy<0);
m2v=rvx; % leaky version of m2
m3v=x; m3v(m3v<0)=0.01*m3v(m3v<0); m3v=m3v+0.5*y; % leaky version of m3
m5v=rvx.*rvy; % leaky version of m5
m6v=rvxy; % leaky version of m6
temp=x+y; 
m10=(exp(temp)-exp(-temp))./(exp(temp)+exp(-temp)); % tanh

m11=x+y; m11(m11<0)=0; % model6=m6=Rec(X+Y), as in convolutional networks

%% PLOT the models

m=m5b; % choose the model you wanna check the spectrum for
fx=fft(x);
fy=fft(y);
fm=fft(m);

figure,
subplot(3,2,1)
plot(t,x,'b')
title('Signal x')
hold on
subplot(3,2,3)
plot(t,y,'r')
title('Signal y')
subplot(3,2,5)
plot(t,m,'k')
title('Output signal m')
xlim([0 4])
ylim([-0.25 5])

subplot(3,2,2)
plot(freq_vals(freq_inds),abs(fx(freq_inds)),"LineWidth",3)
title("Complex Magnitude of fft Spectrum")
xlabel("f (Hz)")
ylabel("|fx|")
xlim([0 32.4])


subplot(3,2,4)
plot(freq_vals(freq_inds),abs(fy(freq_inds)),"LineWidth",3)
title("Complex Magnitude of fft Spectrum")
xlabel("f (Hz)")
ylabel("|fy|")
xlim([0 32.4])

subplot(3,2,6)
plot(freq_vals(freq_inds),abs(fm(freq_inds)),"LineWidth",3)
title("Complex Magnitude of fft Spectrum")
xlabel("f (Hz)")
ylabel("|fm|")
xlim([0 32.4])



