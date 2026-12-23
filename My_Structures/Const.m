classdef Const
    properties
        
        c=299792458;
        e=1.602176634e-19;
        q=-1.602176634e-19;
        hbar=1.05457181e-34;
        Kb=1.380649e-23; 
        E0_si=5.14*1e11;
        r_si=0.528e-10;
        m=9.1093837e-31;
        eps0=8.8541878188e-12;
        mu0=1.25663706127e-6;
        Energy_si;
        omega0;
        lambda0;
        T;

    end

    methods
        function obj=init(obj,lambda)
              obj.lambda0=lambda;
              obj.omega0=obj.c*2*pi/obj.lambda0;

        end
  end
end