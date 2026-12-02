classdef Field_input
properties 

    Ex;Ey;Ez; 
    Bx;By;Bz;
    Er;B_theta;
    Ez_c;
    Br;E_theta;
    t_arr;
    Nt;
    dt;
    tau;
    E0;
sigma_x;

my_erf;
env_t;
env_t_TPF;
q1;q2;
f0;
OM_eff;

end
  methods
      function obj=init(obj,tau,E0,C,sigma_x, E_type,CEP_in)
               obj.tau=tau;
               obj.E0=E0;
               obj.sigma_x=sigma_x;
     
               
            
             switch E_type
                 case 'Toroidal_Bz'
                     %for focusing 
                  obj.OM_eff=C.omega0*0.31;
                  obj.t_arr=linspace(-8*tau,25.0*obj.tau,60000);
                  case 'Toroidal_Ez'
                  obj.OM_eff=C.omega0*0.31;
                  t_lim=25;
                  obj.t_arr=linspace(-t_lim*tau,t_lim*obj.tau,150000);
                   % t_lim=30;
                   % obj.t_arr=linspace(-t_lim*tau,t_lim*obj.tau,150000);
                 case 'Radial'
                     obj.OM_eff=C.omega0;
                     obj.t_arr=linspace(-12*tau,12.0*obj.tau,65000);
                     %beam size chanage to get the same FWHM
                     obj.sigma_x=sigma_x/sqrt(exp(1));
                 case 'Vortex'
                     obj.OM_eff=C.omega0;
                     obj.t_arr=linspace(-12*tau,12.0*obj.tau,65000);
                     %beam size chanage to get the same FWHM
                     obj.sigma_x=sigma_x/sqrt(exp(1));

                 case 'TPF'
                  obj.OM_eff=C.omega0;
                  obj.t_arr=linspace(-20*tau,20.0*obj.tau,100000);
                 
                 otherwise
                 %for acceleration
                  obj.OM_eff=C.omega0;
                  obj.t_arr=linspace(-12*tau,12.0*obj.tau,65000);
             end
               obj.dt=obj.t_arr(2)-obj.t_arr(1);
               obj.Nt=length(obj.t_arr);

               d_off=1e-50; %avoid singularity
    
               k_0=C.omega0/C.c;
               z_R=pi*obj.sigma_x^2/C.lambda0;
               w_z=@(z) obj.sigma_x.*sqrt(1+(z./z_R).^2);
               R_z=@(z) (z+d_off).*(1+(z_R./(z+d_off)).^2);
               phi_z=@(z) atan(z./z_R);
               %make sure phi_vor is from 0 to 2pi
               %phi_vor=@(x,y) atan(y./(x+d_off))+pi.*(1-sign(x))/2;
               %the ikz term is combined with omega_t in the shift of t
               env_xy_G=@(x,y,z) exp(-(x.^2+y.^2)./w_z(z).^2).*exp(1i.*(-k_0.*(x.^2+y.^2)./(2.*R_z(z))+phi_z(z)));
               env_xy=@(x,y,z) exp(-(x.^2+y.^2)./w_z(z).^2).*exp(1i.*(-k_0.*(x.^2+y.^2)./(2.*R_z(z))+2.*phi_z(z)));
     
                tz=@(t,z) t-z/C.c;
                % few-cycle
                CEP=1i*CEP_in;
                obj.env_t=@(t,z)  (2i.*tz(t,z)./(C.omega0*tau^2)+1).*exp(-tz(t,z).^2./obj.tau^2).*exp(1i.*C.omega0.*tz(t,z)+CEP);
                beta=tan(30*pi/180)/C.c;
                obj.env_t_TPF=@(t,x,z) (2i.*(tz(t,z)-beta.*x)./(C.omega0*tau^2)+1).*exp(-(tz(t,z)-beta.*x).^2./obj.tau^2).*exp(1i.*C.omega0.*tz(t,z)+CEP);
               % obj.env_t_TPF=@(t,x,z) exp(-(tz(t,z)-beta.*x).^2./obj.tau^2).*exp(1i.*C.omega0.*tz(t,z)+CEP);
                %---------------------------------
                %reference of energy from the gaussain beam
                %use the input sigma
                 %---------------------------------
                Coe_energy=C.c*C.eps0*E0^2*obj.tau.*sigma_x^2*(sqrt(pi/2)^3);
                temp_n=(1-sign(cos(2*CEP_in)).*exp(-obj.OM_eff^2*obj.tau^2/2));
                Energy_G=Coe_energy*(1+temp_n./(obj.tau^2*obj.OM_eff^2));

                env_filter=@(t,z) 1+0.*exp(-((t-z/C.c).^2./(tau).^2).^4);

               %------------------
               %gaussian
               %------------------
               switch E_type
                   case 'TPF'
                    obj.Ex=@(t,x,y,z) real(obj.E0.* env_xy_G(x,y,z).*obj.env_t_TPF(t,x,z));
                    obj.Ez=@(t,x,y,z) 0.*t;
                    obj.Ey=@(t,x,y,z) 0.*t;
                    obj.Bx=@(t,x,y,z) 0.*t;
                    obj.By=@(t,x,y,z) obj.Ex(t,x,y,z)./C.c;
                    obj.Bz=@(t,x,y,z) 0.*t;

                   case 'Gaussian'
                
                    obj.Ex=@(t,x,y,z) real(obj.E0.*env_xy_G(x,y,z).*obj.env_t(t,z));
                    obj.Ez=@(t,x,y,z) 0.*t;
                    obj.Ey=@(t,x,y,z) 0.*t;
                    obj.Bx=@(t,x,y,z) 0.*t;
                    obj.By=@(t,x,y,z) obj.Ex(t,x,y,z)./C.c;
                    obj.Bz=@(t,x,y,z) 0.*t;

               %------------------
               %toroidal pulses Ez in center
               %------------------
                    case 'Toroidal_Ez'
                        q1=C.lambda0;
                        %q2=100*q1;
                        q2=sigma_x^2/(q1*2);
                        obj.q1=q1;
                        obj.q2=q2;
        
                        f0=sqrt(Energy_G*(2*q1^3*q2^3)/(pi^2*C.eps0*(q1+q2)));
                        obj.f0=f0;
                        %U_toroidal= pi^2*f0^2*C.eps0*(q1+q2)/(2*q1^3*q2^3);
                        D=@(t,x,y,z) x.^2+y.^2+(q1+1i.*(z-C.c.*t)).*(q2-1i.*(z+C.c.*t));
                        obj.Er=@(t,x,y,z) 4i*f0.*sqrt(x.^2+y.^2).*(q2-q1-2i.*z)./(D(t,x,y,z).^3);
                        obj.B_theta=@(t,x,y,z) 4i*f0.*sqrt(x.^2+y.^2).*(q2+q1-2i.*C.c.*t)./(C.c.*D(t,x,y,z).^3);
                        obj.Ez_c=@(t,x,y,z) -4*f0.*(x.^2+y.^2-(q1+1i.*(z-C.c.*t)).*(q2-1i.*(z+C.c.*t)))./(D(t,x,y,z).^3);
                        obj.Ez=@(t,x,y,z) real(-4*f0.*(x.^2+y.^2-(q1+1i.*(z-C.c.*t)).*(q2-1i.*(z+C.c.*t)))./(D(t,x,y,z).^3));
        
                        obj.Ex=@(t,x,y,z)  env_filter(t,z).*real(obj.Er(t,x,y,z).*x./sqrt(x.^2+y.^2+d_off));
                        obj.Ey=@(t,x,y,z)  env_filter(t,z).*real(obj.Er(t,x,y,z).*y./sqrt(x.^2+y.^2+d_off));
                        obj.Bx=@(t,x,y,z)  env_filter(t,z).*real(-obj.B_theta(t,x,y,z).*y./sqrt(x.^2+y.^2+d_off));
                        obj.By=@(t,x,y,z) env_filter(t,z).*real(obj.B_theta(t,x,y,z).*x./sqrt(x.^2+y.^2+d_off));
                        obj.Bz=@(t,x,y,z) 0.*t;

               %------------------
               %toroidal pulses Bz in center
               %------------------
                      case 'Toroidal_Bz'
                        q1=C.lambda0;
                        %q2=20*q1;%pi*sigma_x^2/q1/2;
                        q2=sigma_x^2/(q1*2);
                        obj.q1=q1;
                        obj.q2=q2;
 

                        f0=sqrt((Energy_G)*(2*q1^3*q2^3)/(pi^2*C.eps0*(q1+q2)))/C.c;
                        obj.f0=f0;
                        %U_toroidal= pi^2*f0^2*C.eps0*(q1+q2)/(2*q1^3*q2^3);
                        D=@(t,x,y,z) x.^2+y.^2+(q1+1i.*(z-C.c.*t)).*(q2-1i.*(z+C.c.*t));
                        obj.Br=@(t,x,y,z) 4i*f0.*sqrt(x.^2+y.^2).*(q2-q1-2i.*z)./(D(t,x,y,z).^3);
                        obj.E_theta=@(t,x,y,z) (-C.c^2)*4i*f0.*sqrt(x.^2+y.^2).*(q2+q1-2i.*C.c.*t)./(C.c.*D(t,x,y,z).^3);
                        obj.Bz=@(t,x,y,z) real(-4*f0.*(x.^2+y.^2-(q1+1i.*(z-C.c.*t)).*(q2-1i.*(z+C.c.*t)))./(D(t,x,y,z).^3));
        
                        obj.Bx=@(t,x,y,z)  real(obj.Br(t,x,y,z).*x./sqrt(x.^2+y.^2+d_off));
                        obj.By=@(t,x,y,z)  real(obj.Br(t,x,y,z).*y./sqrt(x.^2+y.^2+d_off));
                        obj.Ex=@(t,x,y,z)  real(-obj.E_theta(t,x,y,z).*y./sqrt(x.^2+y.^2+d_off));
                        obj.Ey=@(t,x,y,z)  real(obj.E_theta(t,x,y,z).*x./sqrt(x.^2+y.^2+d_off));
                        obj.Ez=@(t,x,y,z)  0.*t;
    
                   % %------------------
                   %vortex pulses
                   %------------------
                       case 'Vortex'
                        Coe_energy=C.c*C.eps0*E0^2*obj.tau.*obj.sigma_x^2*(sqrt(pi/2)^3);
                        temp_n=(1-sign(cos(2*CEP_in)).*exp(-obj.OM_eff^2*obj.tau^2/2));
                        temp_p=(1+sign(cos(2*CEP_in)).*exp(-obj.OM_eff^2*obj.tau^2/2));
                        E_radial=Coe_energy*(1+temp_n./(obj.tau^2*obj.OM_eff^2)+2.*temp_p./(obj.OM_eff^2/C.c^2)/obj.sigma_x^2);

                        obj.E0=obj.E0.*sqrt(Energy_G/E_radial);
                     obj.Ex=@(t,x,y,z) real(obj.E0.*env_xy(x,y,z).*obj.env_t(t,z)...
                         .*(sqrt(2).*(x+1i.*y).*obj.sigma_x./(w_z(z).^2)) );
                     obj.Ez=@(t,x,y,z)  0.*t;
                     obj.Ey=@(t,x,y,z)  0.*t;
                     obj.Bx=@(t,x,y,z)  0.*t;
                     obj.By=@(t,x,y,z)  obj.Ex(t,x,y,z)./C.c;
                     obj.Bz=@(t,x,y,z)  0.*t;
    
                   % %------------------
                   %radiuly polarized
                   %------------------
                       case 'Radial'

                        %---------------------------------
                        %reference of energy from the radial pulse
                        %use the modified sigma
                         %---------------------------------
                        Coe_energy=C.c*C.eps0*E0^2*obj.tau.*obj.sigma_x^2*(sqrt(pi/2)^3);
                        temp_n=(1-sign(cos(2*CEP_in)).*exp(-obj.OM_eff^2*obj.tau^2/2));
                        temp_p=(1+sign(cos(2*CEP_in)).*exp(-obj.OM_eff^2*obj.tau^2/2));
                        E_radial=Coe_energy*(1+temp_n./(obj.tau^2*obj.OM_eff^2)+2.*temp_p./(obj.OM_eff^2/C.c^2)/obj.sigma_x^2);

                        obj.E0=obj.E0.*sqrt(Energy_G/E_radial);
                        obj.Er=@(t,x,y,z) sqrt(2).*obj.E0.*env_xy(x,y,z).*obj.env_t(t,z).*(sqrt(x.^2+y.^2).*obj.sigma_x./(w_z(z).^2));
                        obj.Ez_c=@(t,x,y,z) (sqrt(2).*2*obj.E0.*obj.sigma_x./(k_0.*w_z(z).^2))...
                         .*(-k_0.*(x.^2+y.^2)./(2.*R_z(z))+(1/1i).*(1-(x.^2+y.^2)./w_z(z).^2)).*env_xy(x,y,z).*obj.env_t(t,z);
                    
                     %Exyz are all real

                     obj.Ez=@(t,x,y,z) real(obj.Ez_c(t,x,y,z));
                     obj.B_theta=@(t,x,y,z)  obj.Er(t,x,y,z)./C.c;
    
                     obj.Ex=@(t,x,y,z)  real(obj.Er(t,x,y,z).*x./sqrt(x.^2+y.^2+d_off));
                     obj.Ey=@(t,x,y,z)  real(obj.Er(t,x,y,z).*y./sqrt(x.^2+y.^2+d_off));
                     obj.Bx=@(t,x,y,z)  real(-obj.B_theta(t,x,y,z).*y./sqrt(x.^2+y.^2+d_off));
                     obj.By=@(t,x,y,z) real(obj.B_theta(t,x,y,z).*x./sqrt(x.^2+y.^2+d_off));
                     obj.Bz=@(t,x,y,z) 0.*t;
          end
         
         
     end
 end
end