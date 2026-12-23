function get_toroidal_spatial_spectrum(EM,C)
            %should be along r but here I choose along x, y=0
            x=linspace(0,30*C.lambda0,300)';
            z=linspace(0,20*C.lambda0,201);
            t=linspace(-280*C.lambda0./C.c,280*C.lambda0./C.c,180001);
            U_toroidal=pi^2*EM.f0^2*C.eps0*(EM.q1+EM.q2)/(2*EM.q1^3*EM.q2^3);
            Er=(EM.Er( t,x,0,0));
            Ez=(EM.Ez_c( t,x,0,0));
            B_theta=(EM.B_theta( t,x,0,0));
            freq_0=C.c/EM.q1;
            dt=t(2)-t(1);
            dx=x(2)-x(1);
            f=linspace(-1/(2*dt),1/(2*dt),length(t));
            df=1/dt/length(f);
            dw=df*2*pi;
            Er_w=fftshift(fft(ifftshift(Er,2),[],2),2)./(length(f)*df);
            Ez_w=fftshift(fft(ifftshift(Ez,2),[],2),2)./(length(f)*df);
            Btheta_w=fftshift(fft(ifftshift(B_theta,2),[],2),2)./(length(f)*df);
            f_half_r=fix(length(f)/2+1):length(t);
            f_half=f(f_half_r);
            figure
            subplot(1,3,1)
            imagesc(f_half./freq_0,x./C.lambda0,abs(Er_w(:,fix(length(f)/2+1):end)))
             ylabel('r')
             xlabel('f/f0')
             ylim([0,23])
             xlim([0,1])
             set(gca,'YDir','normal')
             title('E_r(\omega)')
             colormap(hot)
           subplot(1,3,2)
            hz=imagesc(f_half./freq_0,x./C.lambda0,abs(Ez_w(:,fix(length(f)/2+1):end)))
             ylabel('r')
             xlabel('f/f0')
             ylim([0,23])
             xlim([0,1])
             set(gca,'YDir','normal')
             title('E_z(\omega)')
            colormap(hot)
            subplot(1,3,3)
            hz=imagesc(f_half./freq_0,x./C.lambda0,abs(Btheta_w(:,fix(length(f)/2+1):end)))
             ylabel('r')
             xlabel('f/f0')
             ylim([0,23])
             xlim([0,1])
             set(gca,'YDir','normal')
             title('B_theta(\omega)')
            colormap(hot)


%------------------------
%compare with analytical spectrum 
%------------------------

w_ana=f_half.*(2*pi);
a_p=(-1i*(EM.q1+EM.q2)+sqrt(4*x.^2-(EM.q1-EM.q2)^2))./(2*C.c);
a_m=(-1i*(EM.q1+EM.q2)-sqrt(4*x.^2-(EM.q1-EM.q2)^2))./(2*C.c);
Res_1=0.5*exp(-1i.*w_ana.*a_p).*(12./(a_p-a_m).^5+6i.*w_ana./(a_p-a_m).^4-w_ana.^2./(a_p-a_m).^3);
Res_2=0.5*exp(-1i.*w_ana.*a_m).*(-12./(a_p-a_m).^5+6i.*w_ana./(a_p-a_m).^4+w_ana.^2./(a_p-a_m).^3);

coe=8*pi*EM.f0*x.*(EM.q2-EM.q1)./C.c^6;
Er_w_ana=coe.*(Res_2+Res_1);

Res_z1=exp(-1i.*w_ana.*a_p).*(-2./(a_p-a_m).^3-1i.*w_ana./(a_p-a_m).^2);
Res_z2=exp(-1i.*w_ana.*a_m).*(+2./(a_p-a_m).^3-1i.*w_ana./(a_p-a_m).^2);
Ez_w_ana=(8i*pi.*EM.f0./C.c.^4).*(Res_z1+Res_z2)-2.*Er_w_ana.*x./(EM.q2-EM.q1)./(1i);



% 
% figure
% subplot(1,2,1)
% imagesc(w_ana./(2*pi*C.c/C.lambda0),x./C.lambda0,abs(Er_w_ana))
% ylabel('r')
% xlabel('f/f0')
% ylim([0,20])
% xlim([0,1])
% set(gca,'YDir','normal')
% title('E_r(\omega) analytical')
% subplot(1,2,2)
% imagesc(w_ana./(2*pi*C.c/C.lambda0),x./C.lambda0,abs(Ez_w_ana))
% ylabel('r')
% xlabel('f/f0')
% ylim([0,20])
% xlim([0,1])
% set(gca,'YDir','normal')
% title('E_z(\omega) analytical')

%------------------------
%effective center frequency and bandwidth
%------------------------
alpha_p=real(((EM.q1+EM.q2)-sqrt((EM.q1-EM.q2)^2-4*x.^2))./(2*C.c));
alpha_m=real(((EM.q1+EM.q2)+sqrt((EM.q1-EM.q2)^2-4*x.^2))./(2*C.c));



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
   %fc_x(2,x_iter)=sum(Ez_w_x.*f_half)/sum(Ez_w_x)./freq_0;

end
f_weightr=abs(Er_w(:,f_half_r)).^2;
f_weightz=abs(Ez_w(:,f_half_r)).^2;
fc_x(1,:)=sum(f_weightr.*f_half,2)./sum(f_weightr,2)./freq_0;
fc_x(2,:)=sum(f_weightz.*f_half,2)./sum(f_weightz,2)./freq_0;
%the zero frequeny whatever is always zero
fc_x(:,1)=0;
figure
subplot(1,3,1)
plot(BW_x(1,:),x./C.lambda0)
hold on
plot(BW_x(2,:),x./C.lambda0)
xlabel('f/f_0')
ylabel('r/\lambda_0')
title('effective bw')
subplot(1,3,2)
fc_rho_ana=3*C.c*(EM.q1+EM.q2)./(EM.q1*EM.q2+x.^2)./(2*pi*freq_0);
plot(fc_x(1,:),x./C.lambda0)
hold on
plot(fc_x(2,:),x./C.lambda0)
hold on
plot(fc_rho_ana,x./C.lambda0)
xlabel('f/f_0')
xlim([0,1])
ylabel('r/\lambda_0')
title('effective center frequency')
subplot(1,3,3)
plot(fpeak_x(1,:),x./C.lambda0)
hold on
plot(fpeak_x(2,:),x./C.lambda0)
xlabel('f/f_0')
ylabel('r/\lambda_0')
xlim([0,1])
title('peak center frequency')
yline(sqrt(2*EM.q2*EM.q1)/EM.q1)
yline(sqrt(EM.q2*EM.q1/5)/EM.q1)
%------------------------
%total carrier frequency and BW
%------------------------
x_range=1:sum(x<EM.sigma_x);
total_div=sum((sum(abs(Er_w(x_range,f_half_r)).^2,2)+sum(abs(Ez_w(x_range,f_half_r)).^2,2)).*x(x_range));
fc=sum((sum(abs(Er_w(x_range,f_half_r)).^2,2).*fc_x(1,x_range)'+sum(abs(Ez_w(x_range,f_half_r)).^2,2).*fc_x(2,x_range)').*x(x_range))./total_div;


BW_c=sum((sum(abs(Er_w(x_range,f_half_r)).^2,2).*BW_x(1,x_range)'+sum(abs(Ez_w(x_range,f_half_r)).^2,2).*BW_x(2,x_range)').*x(x_range))./total_div;
%------------------------
%representative carrier frequency and BW
%------------------------
figure;plot(x,sum(abs(Er_w(:,f_half_r)).^2.*f_half.*df,2))
x_peak=sqrt(EM.q1*EM.q2/5);
xline(x_peak)
title('spatial profile')
xr_p=sum(x<x_peak);
%xr_p=sum(fc_x(1,:)>fc); %plot at the center frequency
tau_gaussian_eff=4*sqrt(log(2))/(BW_c*freq_0*2*pi);
Et_gaussian=EM.E0.*(2i.*t./(2*pi*fc.*freq_0*tau_gaussian_eff.^2)+1).*exp(-t.^2./tau_gaussian_eff.^2).*exp(2i*pi*fc.*freq_0.*t+1i*pi/2);
figure;
plot(t.*1e15,real(Er(xr_p,:)))
% hold on
% plot(t.*1e15,imag(Er(xr_p,:))./max(imag(Er(xr_p,:))))
%tau_gaussian_eff=EM.tau.*E_BW_gaussian/BW;
hold on
plot(t.*1e15,real(Et_gaussian))
legend('Er real','Gaussian')
xlim([-18,18])
title(['fc' num2str(fc)])


%------------------------
%int_0 infty |Er(w)|dw
%------------------------
% Er_x_ana=8*EM.f0*pi.*x.*(EM.q2-EM.q1)./(EM.q1*EM.q2+x.^2).^3;
% figure
% plot(x,Er_x)
% hold on
% plot(x,Er_x_ana)
%------------------------
%compare after dw integral
%only valid before x<(q2-q1)/2
%------------------------
% n=2;
% func1=sum(real(exp(-2i*pi*f_half.*a_p)).*(2*pi*f_half).^n,2).*(df*2*pi);
% func2=sum(real(exp(-2i*pi*f_half.*a_m)).*(2*pi*f_half).^n,2).*(df*2*pi);
% ana1=gamma(n+1)./abs(a_p).^(n+1);
% ana2=gamma(n+1)./abs(a_m).^(n+1);
% ----------
% for w|Er|
% ----------
% int_w=sum(abs(Er_w(:,fix(length(f)/2+1):end)).*2*pi.*f_half,2).*dw;
%a=alpha_m-alpha_p;
% coe=4*pi*x.*EM.f0*(EM.q2-EM.q1)./C.c^6; 
% int_w_num=coe.*(1./(alpha_m.^2.*alpha_p.^2)-4./a.^4).*6.*(EM.q1+EM.q2)./C.c./(alpha_m.^2.*alpha_p.^2);
% int_base_w=sum(abs(Er_w(:,fix(length(f)/2+1):end)),2).*dw;
%base_num_r=8.*EM.f0.*pi.*(EM.q2-EM.q1).*x./(EM.q1*EM.q2+x.^2).^3;
% ----------
% for w|Ez|
% ----------
% e_sum=(exp(-alpha_p.*w_ana)+exp(-alpha_m.*w_ana));
% e_min=(-exp(-alpha_p.*w_ana)+exp(-alpha_m.*w_ana));
% C_A=e_min.*x.^2/C.c^2./(a);
% C_B=(1+6.*(x.^2./C.c^2)./a.^2).*(exp(-alpha_p.*w_ana)+exp(-alpha_m.*w_ana)).*e_sum;
% C_C=(2./a+12.*(x.^2./C.c^2)./a.^3).*e_min;
% 
% w_root1=(-C_B+sqrt(C_B.^2-4.*C_A.*C_C))./(2.*C_A);
% w_root2=(-C_B-sqrt(C_B.^2-4.*C_A.*C_C))./(2.*C_A);
% 
% root_surf=C_A.*w_ana.^2+C_B.*w_ana+C_C;
% %base_z=sum(Res_z,2)*dw;
% int_z=sum(abs(Ez_w(:,f_half_r)),2).*dw;
% int_z2=sum(abs(Ez_w_ana),2).*dw;
% num_z=-(8*pi*EM.f0/C.c^4).*((2./a.^2).*(alpha_p.*alpha_m)-(alpha_p.^2+alpha_m.^2)./(alpha_p.^2.*alpha_m.^2)./a.^2)-2.*base_num_r.*x./(EM.q2-EM.q1);
% 
% %------------------------
% %compare after rho drho
% %------------------------
% figure
% plot(num_z)
% hold on
% plot(int_z)
% hold on
%plot(int_z2)
end