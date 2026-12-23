function get_radial_spatial_spectrum(EM,C)
            %should be along r but here I choose along x, y=0
            x=linspace(0,30*C.lambda0,300)';
            z=linspace(0,20*C.lambda0,201);
            t=linspace(-280*C.lambda0./C.c,280*C.lambda0./C.c,180001);

            Er=(EM.Er( t,x,0,0));
            Ez=(EM.Ez_c( t,x,0,0));
            lambda_0=0.8e-6;
            freq_0=C.c/0.8e-6;
            dt=t(2)-t(1);
            dx=x(2)-x(1);
            f=linspace(-1/(2*dt),1/(2*dt),length(t));
            df=1/dt/length(f);

            Er_w=fftshift(fft(ifftshift(Er,2),[],2),2)./(length(f)*df);
            Ez_w=fftshift(fft(ifftshift(Ez,2),[],2),2)./(length(f)*df);
            f_half_r=fix(length(f)/2+1):length(t);
            f_half=f(f_half_r);
            figure
            subplot(1,2,1)
            imagesc(f_half./freq_0,x./lambda_0,abs(Er_w(:,fix(length(f)/2+1):end)))
             ylabel('r')
             xlabel('f/f0')
             ylim([0,23])
             xlim([0,1])
             set(gca,'YDir','normal')
             title('E_r(\omega)')
             colormap(hot)
           subplot(1,2,2)
            hz=imagesc(f_half./freq_0,x./lambda_0,abs(Ez_w(:,fix(length(f)/2+1):end)))
             ylabel('r')
             xlabel('f/f0')
             ylim([0,23])
             xlim([0,1])
             set(gca,'YDir','normal')
             title('E_z(\omega)')
            colormap(hot)



%------------------------
%effective center frequency and bandwidth
%------------------------

BW_x=zeros(2,length(x));
fc_x=zeros(2,length(x));
fpeak_x=zeros(2,length(x));

for x_iter=1:length(x)
   Er_w_x=abs(Er_w(x_iter,f_half_r));
   Ez_w_x=abs(Ez_w(x_iter,f_half_r));
   if x_iter~=1
   f_sec=f_half(Er_w_x>(0.5*max(Er_w_x)));
   BW_x(1,x_iter)=(f_sec(end)-f_sec(1))/freq_0;
   fpeak_x(1,x_iter)=f_half(Er_w_x==max(Er_w_x))./freq_0;

   end
   f_sec_z=f_half(Ez_w_x>(0.5*max(Ez_w_x)));
   f_sec_z_1=diff(f_sec_z);
   f_sec_end=find(f_sec_z_1>2*f_sec_z_1(1));
   %---------------------------
   %only get the first peak of Ez
   %---------------------------
   if(isempty(f_sec_end))
   BW_x(2,x_iter)=(f_sec_z(end)-f_sec_z(1))/freq_0;
   else
   BW_x(2,x_iter)=(f_sec_z(f_sec_end(1))-f_sec_z(1))/freq_0;
   end
   fpeak_x(2,x_iter)=f_half(Ez_w_x==max(Ez_w_x))./freq_0;
   fc_x(2,x_iter)=sum(Ez_w_x.*f_half)/sum(Ez_w_x)./freq_0;

end
fc_x(1,:)=sum(abs(Er_w(:,f_half_r)).*f_half,2)./sum(abs(Er_w(:,f_half_r)),2)./freq_0;
fc_x(1,1)=0;
fc_x(2,:)=sum(abs(Ez_w(:,f_half_r)).*f_half,2)./sum(abs(Ez_w(:,f_half_r)),2)./freq_0;

figure
subplot(1,3,1)
plot(BW_x(1,:),x./lambda_0)
hold on
plot(BW_x(2,:),x./lambda_0)
xlabel('f/f_0')
ylabel('r/\lambda_0')
title('effective bw')
subplot(1,3,2)

plot(fc_x(1,:),x./lambda_0)
hold on
plot(fc_x(2,:),x./lambda_0)
xlabel('f/f_0')
xlim([0,1])
ylabel('r/\lambda_0')
title('effective center frequency')
subplot(1,3,3)
plot(fpeak_x(1,:),x./lambda_0)
hold on
plot(fpeak_x(2,:),x./lambda_0)
xlabel('f/f_0')
ylabel('r/\lambda_0')
xlim([0,1])
title('peak center frequency')

%------------------------
%total carrier frequency and BW
%------------------------
x_range=1:sum(x<EM.sigma_x);
total_div=sum((sum(abs(Er_w(x_range,f_half_r)).^2,2)+sum(abs(Ez_w(x_range,f_half_r)).^2,2)).*x(x_range));
fc=sum((sum(abs(Er_w(x_range,f_half_r)).^2,2).*fc_x(1,x_range)'+sum(abs(Ez_w(x_range,f_half_r)).^2,2).*fc_x(2,x_range)').*x(x_range))./total_div;


BW_c=sum((sum(abs(Er_w(x_range,f_half_r)).^2,2).*BW_x(1,x_range)'+sum(abs(Ez_w(x_range,f_half_r)).^2,2).*BW_x(2,x_range)').*x(x_range))./total_div;


end