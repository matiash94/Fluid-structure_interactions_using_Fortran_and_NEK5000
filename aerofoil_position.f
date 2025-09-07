      subroutine set_aerofoil_position()
      implicit none
      include 'SIZE'
      include 'TOTAL'
      include 'NEKUSE'
      real x_aero, y_aero, z_aero, y_vel, ang_aero, ang_vel, uin
      real w1,w2,a1,a2
      common /aerofoil_pos/ x_aero, y_aero, z_aero, y_vel, ang_aero
      real ff1(4)
      real ff2(4)
         
      real gg1(4)
      real gg2(4)  
      save w1,w2,ff1,ff2,a1,a2,gg1,gg2
      
      real mom, mom1, mom2, mom3, ecg !aerodynamic moment
      
      real VelTri(1, ldim)         ! Velocidades geradas pela com_vel_tri
      common /velocity_tri/ VelTri
      real alpha_test, uxx, uyy
      
      real F2d_lift, F2d_drag, epsilon
      common /force_params/ F2d_lift, F2d_drag, epsilon
      
      real kt0, kt, kt1, tita1, tita2
      
      tita1=10.0*pi/180.0
      tita2=17.0*pi/180.0
      kt0=2.29
      kt1 = 3.88
      kt=2.29
      
      ecg = 0.0225*1.0 !distancia entre eje elastico y CG.. si es >0 el CG esta por detras del e.a. 
      uin= 14.0*1.0 !freestream velocity
    
      if (istep .eq. 0) then 
      	w1=0.0!posicion vertical inicial [m]
      	w2=0.0!velocidad vertical inicial [m/s]
      	ff1(1)=w2
      	ff2(1)=(F2d_lift - 143.4*w1)/0.1291
      	
      	a1=0.0!posicion angular inicial [rad]
      	a2=1.57!velocidad angular inicial [rad/s]
      	gg1(1)=a2
      	
      	mom1=F2d_lift*ecg
      	mom2=0.5*1.225*uin*0.15**2*(0.15*3.1415*0.125*a2)
      	mom3=143.4*w1*ecg
      	mom=mom1-mom2-mom3
      
      	gg2(1)=(mom - kt*a1)/(0.000093125) !is not necessary to update kt in time=0, the rotation angle is less than 10 degrees.
      endif
      if (istep.ge.1 .and. istep.le.3) then
      	w1=w2*dt+w1!Euler simple para calcular la posicion vertical en el siguiente paso de tiempo
      	w2=w2+dt*(F2d_lift - 143.4*w1)/0.1291!Euler simple para calcular la velocidad vertical en el siguiente dt
      	a1=a2*dt+a1
      	
      	mom1=F2d_lift*ecg
      	mom2=0.5*1.225*uin*0.15**2*(0.15*3.1415*0.125*a2)
      	mom3=143.4*w1*ecg
      	mom=mom1-mom2-mom3
      	
      	if(abs(a1)<tita1) then
        kt=kt0
        endif
        if(abs(a1)>tita1) then
        kt=(kt1-kt0)*(abs(a1)-tita1)/(tita2-tita1) + kt0
        endif
      	
      	a2=a2+dt*(mom - kt*a1)/(0.000093125)

      	if (istep.eq.1) then
      		ff1(2)=w2
      		ff2(2)=(F2d_lift - 143.4*w1)/0.1291
      		gg1(2)=a2
      		
      		mom1=F2d_lift*ecg
      	        mom2=0.5*1.225*uin*0.15**2*(0.15*3.1415*0.125*a2)
      	        mom3=143.4*w1*ecg
      	        mom=mom1-mom2-mom3
      	        
      		gg2(2)=(mom - kt*a1)/(0.000093125)
      	endif
      	if (istep.eq.2) then
      		ff1(3)=w2
      		ff2(3)=(F2d_lift - 143.4*w1)/0.1291
      		gg1(3)=a2
      		
      		mom1=F2d_lift*ecg
      	        mom2=0.5*1.225*uin*0.15**2*(0.15*3.1415*0.125*a2)
      	        mom3=143.4*w1*ecg
      	        mom=mom1-mom2-mom3
      	        
      		gg2(3)=(mom - kt*a1)/(0.000093125)
        endif
        if(istep.eq.3) then
        	ff1(4)=w2
        	ff2(4)=(F2d_lift - 143.4*w1)/0.1291
        	gg1(4)=a2
        	
        	mom1=F2d_lift*ecg
      	        mom2=0.5*1.225*uin*0.15**2*(0.15*3.1415*0.125*a2)
      	        mom3=143.4*w1*ecg
      	        mom=mom1-mom2-mom3
      	        
      		gg2(4)=(mom - kt*a1)/(0.000093125)
        endif
      endif
      if (istep.ge.4) then
      	w1=w1+(dt/24)*(55.0*ff1(4)-59.0*ff1(3)+37.0*ff1(2)-9.0*ff1(1))
      	w2=w2+(dt/24)*(55.0*ff2(4)-59.0*ff2(3)+37.0*ff2(2)-9.0*ff2(1))
      	      	
      	ff1(1)=ff1(2)
      	ff1(2)=ff1(3)
      	ff1(3)=ff1(4)
      	ff1(4)=w2
      	
      	ff2(1)=ff2(2)
      	ff2(2)=ff2(3)
      	ff2(3)=ff2(4)
      	ff2(4)=(F2d_lift - 143.4*w1)/0.1291
      	
        a1=a1+(dt/24)*(55.0*gg1(4)-59.0*gg1(3)+37.0*gg1(2)-9.0*gg1(1))
      	a2=a2+(dt/24)*(55.0*gg2(4)-59.0*gg2(3)+37.0*gg2(2)-9.0*gg2(1))
      	
      	gg1(1)=gg1(2)
      	gg1(2)=gg1(3)
      	gg1(3)=gg1(4)
      	gg1(4)=a2
      	
      	gg2(1)=gg2(2)
      	gg2(2)=gg2(3)
      	gg2(3)=gg2(4)
      	mom1=F2d_lift*ecg
      	mom2=0.5*1.225*uin*0.15**2*(0.15*3.1415*0.125*a2)
      	mom3=143.4*w1*ecg
      	mom=mom1-mom2-mom3
      	
      	if(abs(a1)<tita1) then
        kt=kt0
        endif
        if(abs(a1)>tita1) then
        kt=(kt1-kt0)*(abs(a1)-tita1)/(tita2-tita1) + kt0
        endif
      	
      	gg2(4)=(mom - kt*a1)/(0.000093125)
      	
      endif
      
      y_aero = w1
      y_vel = w2
      ang_aero = a1
      ang_vel = a2
      x_aero = 0.0
      z_aero = 0.0
      uxx = VelTri(1, 1)
      uyy = VelTri(1, 2)
      alpha_test = 0.0 + atan2(VelTri(1, 2), VelTri(1,1))
      
c----------------------------------------------------------------------  
      if (mod(ISTEP,10).eq.0) then
        if(nid.eq.0) then ! output thrust and power at every timestep 
                        ! (important for non-symmetric cases such as yaw)
           OPEN(13,FILE='results.dat', ACCESS='append')
           !do k=1,nrotors
           !WRITE(13,12) 'time:', time, 'istep:', istep, ' y_aero:', y_aero, ' velocity:', um2(2), 'theta:', theta1
           WRITE(13,12) time, istep, y_aero, y_vel, F2d_lift, ang_aero,
     &      uxx, uyy, alpha_test, mom, ang_vel, mom1, mom2, mom3
           !enddo
 12        FORMAT(f11.5,1x,I4,1x,12(f11.5,1x))
           CLOSE(13)
        endif
      endif
c---------------------------------------------------------------------        
      !print *, 'istep:', istep, ' y_aero:', y_aero, ' velocity:', um2(2), 'theta:', theta1
      return
      end
