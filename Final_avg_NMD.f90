module consts

  integer,parameter :: maxc=10000, numax=500
  real(8),parameter :: an=6.02217d23,                 &
       &               pl=6.626068d-34,               &
       &               kb=1.38066d-23,                &
       &               e =1.60217733d-19,             &
       &               wmc=12.d-3/an,                 &
       &               ev=1.602177d-19,               &
       &               cm=0.0299792458d0,             &
       &               mu=1.66053886d-27,             &
       &               cv=299792458d0,                &
       &               eps=1.d-16,                    &
       &               Pi=3.141592
end module consts

module root
  use consts
  integer n_root, Ntot
  integer flag(maxc), str_n(maxc)
  real mass, dt, dl0, V_growth
  real root_loc(maxc,2),para1,para2
  real Temp, Temp_r, Nl, strain(2,maxc),angle(2,maxc),strain1(2,maxc)
end module root

module var
  use consts
  integer Ntot,natom, time
  real*8 ru(3,maxc,numax), dr(3,maxc,numax), dv(3,maxc,numax), &
       & r(3,maxc,numax), f(3,maxc,numax), v(3,maxc,numax),  &
       & th(3,maxc,numax), dth(3,maxc,numax), &
       & ome(maxc,numax), Torq(maxc,numax), f0(3,maxc,numax),&
       & dr11(numax),dr22(numax),dr33(numax),k_sp0
  real(8) k_sp, k_ang, loca, Lt0,sign_x(maxc),sign_y(maxc),sign_z(maxc)
  integer f_x(maxc),f_y(maxc),f_z(maxc) 
end module var


program CGMD

  use consts
  use root
  use var

  implicit integer (A-Z)
  
  real vx0,vy0,vz0,dx0,dy0,dz0

  open(111,file='disp_50.avg',status='old')
  open(222,file='velo_50.avg',status='old')

  open(11,file='parameter.dat',status='old')
  open(12,file='coord_str.dat',status='old')

  open(333,file='disp_ends.avg',status='old')
  open(444,file='velo_ends.avg',status='old')

  open(20,file='anharmonicity_strain.dat')
  open(21,file='CGMD_lj_NMD.xyz')
  open(22,file='anharmonicity_diffusion.dat')
  open(23,file='comparison.dat')
  open(24,file='disp_.dat')
  open(25,file='velo_.dat')
 ! open(26,file='collision_z.dat')

read(12,*) natom  !not using 
read(12,*) n_root
read(12,*) Ntot_init !not using

para2=90 
para1=80 


Natom=0
read(11,*) Nt
read(11,*) mass
read(11,*) dt
read(11,*) dl0
read(11,*) V_growth

V_growth=0

k_sp0=448.656/2 
k_ang=2311/5/1.21 

Temp=273.5
n_root=2

close(11)
close(12)



do j=1,2

call initial1

read(333,*) r(1,1,j), r(2,1,j), r(3,1,j)
read(444,*) v(1,1,j), v(2,1,j), v(3,1,j)

angle(1,j)=0
strain(1,j)=0
strain1(1,j)=0

end do
 


do j=1,2

call initial2

read(333,*) r(1,2,j), r(2,2,j), r(3,2,j)
read(444,*) v(1,2,j), v(2,2,j), v(3,2,j)

angle(2,j)=0
strain(2,j)=0
strain1(2,j)=0

end do 



do j=3,42

call initial1

f0(1,1,j)=0
f0(2,1,j)=0
f0(3,1,j)=0

read(111,*) r(1,1,j), r(2,1,j), r(3,1,j)
read(222,*) v(1,1,j), v(2,1,j), v(3,1,j)

angle(1,j)=0
strain(1,j)=0
strain1(1,j)=0

end do



do j=3,42

call initial2

f0(1,2,j)=0
f0(2,2,j)=0
f0(3,2,j)=0

read(111,*) r(1,2,j), r(2,2,j), r(3,2,j)
read(222,*) v(1,2,j), v(2,2,j), v(3,2,j)

angle(2,j)=0
strain(2,j)=0
strain1(2,j)=0

end do



do j=43,44

call initial1

read(333,*) r(1,1,j), r(2,1,j), r(3,1,j)
read(444,*) v(1,1,j), v(2,1,j), v(3,1,j)

angle(1,j)=0
strain(1,j)=0
strain1(1,j)=0

end do 



do j = 43,44

call initial2

read(333,*) r(1,2,j), r(2,2,j), r(3,2,j)
read(444,*) v(1,2,j), v(2,2,j), v(3,2,j)

angle(2,j)=0
strain(2,j)=0
strain1(2,j)=0

end do



do i=1,2

f_x(i)=0
f_y(i)=0
f_z(i)=0

end do 



do t=1,Nt

time=t

call integration

if (mod(time,500)==0) then 

write(21,*) 88
write(21,*) 'ATOMS'

do i=1,2
do j=1,str_n(i) 
   write(21,*) i, r(1,i,j), r(2,i,j), r(3,i,j) 
end do 
end do

write(*,*) time

end if

if (mod(time,10)==0) then 
 i=2

do j=1,str_n(i)

 write(24,*) r(1,i,j), r(2,i,j), r(3,i,j)
 write(25,*) v(1,i,j), v(2,i,j), v(3,i,j)

end do 
end if

end do


2000 format(e15.7,'     ',e15.7)
2001 format(e15.7,' ',e15.7,' ',e15.7)
2002 format(a) 
2003 format(i5)
2005 format(e15.7,'         ',e15.7)


close(12)
close(20)
close(21)
close(22)
close(23)
close(24)

end program CGMD




subroutine calcul_F

use consts
use root
use var

real*8 dx, dy, dz, dl_,dr1,dr2,dr3
real*8 dx1, dy1, dz1, dx2, dy2, dz2
real*8 dl1, dl2, dl3,cosB,ang_B,sinB
real*8 T, f1_ang, f2_ang, d1_1, d1_2, d1_3, d2_1, d2_2, d2_3
real*8 td1_1, td1_2, td1_3, ABS_td
real*8 dd1_1, dd1_2, dd1_3, dd2_1, dd2_2, dd2_3, dd3_1, dd3_2, dd3_3
real*8 dd1_10, dd1_20, dd1_30, dd2_10, dd2_20, dd2_30, dd3_10, dd3_20, dd3_30
real*8 ABS_d1, ABS_d2, L_lj, epsilon, sig, ABS_d3
real*8 eps_, sig_,delt,Sum_u_s2, Sum_v_s2, Sum_uv(2)
integer i,j

i=1
do j=1,str_n(i)
 f(1,i,j)=0
 f(2,i,j)=0
 f(3,i,j)=0
end do

do j=1,str_n(i)-1
 dx=r(1,i,j+1)-r(1,i,j)
 dy=r(2,i,j+1)-r(2,i,j)
 dz=r(3,i,j+1)-r(3,i,j)

 dl_=sqrt(dx*dx+dy*dy+dz*dz)

 test=(dl_-dl0)/dl0 !+(dy**2+dz**2+(dx-dl0)**2)/2/dl0)/dl0

 k_sp=k_sp0 !*(-(dl_/1.21)*0.2+1)

 f(1,i,j)=f(1,i,j)+k_sp*test*dx/dl_
 f(1,i,j+1)=f(1,i,j+1)-k_sp*test*dx/dl_

 f(2,i,j)=f(2,i,j)+k_sp*test*dy/dl_
 f(2,i,j+1)=f(2,i,j+1)-k_sp*test*dy/dl_

 f(3,i,j)=f(3,i,j)+k_sp*test*dz/dl_
 f(3,i,j+1)=f(3,i,j+1)-k_sp*test*dz/dl_

 end do


i=2
do j=1,str_n(i)
 f(1,i,j)=0
 f(2,i,j)=0
 f(3,i,j)=0
end do

do j=1,str_n(i)-1
 dx=r(1,i,j+1)-r(1,i,j)
 dy=r(2,i,j+1)-r(2,i,j)
 dz=r(3,i,j+1)-r(3,i,j)

 dl_=sqrt(dx*dx+dy*dy+dz*dz)
 test=(dl_-dl0)/dl0 !+(dx**2+dz**2+(dy-dl0)**2)/2/dl0)/dl0

 k_sp=k_sp0 !*(-(dl_/1.21)*0.5+1)

 f(1,i,j)=f(1,i,j)+k_sp*test*dx/dl_
 f(1,i,j+1)=f(1,i,j+1)-k_sp*test*dx/dl_

 f(2,i,j)=f(2,i,j)+k_sp*test*dy/dl_
 f(2,i,j+1)=f(2,i,j+1)-k_sp*test*dy/dl_

 f(3,i,j)=f(3,i,j)+k_sp*test*dz/dl_
 f(3,i,j+1)=f(3,i,j+1)-k_sp*test*dz/dl_

 end do
 100 continue


                                                            
i=1
do j=1,str_n(i)-2

 dx1=(r(1,i,j)-r(1,i,j+1))
 dy1=(r(2,i,j)-r(2,i,j+1))
 dz1=(r(3,i,j)-r(3,i,j+1))

 dl1=sqrt(dx1*dx1+dy1*dy1+dz1*dz1)

 dx2=(r(1,i,j+2)-r(1,i,j+1))
 dy2=(r(2,i,j+2)-r(2,i,j+1))
 dz2=(r(3,i,j+2)-r(3,i,j+1))

 dl2=sqrt(dx2*dx2+dy2*dy2+dz2*dz2)

 dx3=(r(1,i,j+2)-r(1,i,j))
 dy3=(r(2,i,j+2)-r(2,i,j))
 dz3=(r(3,i,j+2)-r(3,i,j))

 dl3=sqrt(dx3*dx3+dy3*dy3+dz3*dz3)

 d1_10=(-dy1*dz2+dy2*dz1)
 d1_20=(dx1*dz2-dz1*dx2)
 d1_30=(-dx1*dy2+dx2*dy1)

 ABS_d1=sqrt(d1_10*d1_10+d1_20*d1_20+d1_30*d1_30)

 d1_10=(-dy1*dz2+dy2*dz1)/ABS_d1
 d1_20=(dx1*dz2-dz1*dx2)/ABS_d1
 d1_30=(-dx1*dy2+dx2*dy1)/ABS_d1


 td1_1=0!(dx2+dx1)*(Sum_uv(1)/2)/2/dl0/dl0*10
 td2_1=0
 td3_1=0!(dz2+dz1)*(Sum_uv(1)/2)/2/dl0/dl0*10

 cosB=(dx1*dx2+dy1*dy2+dz1*dz2)/dl1/dl2
 if (cosB >1) then
 cosB=1
else if (cosB<-1) then
 cosB=-1
end if

 sinB=sqrt(1-cosB*cosB)
 ang_B=acos(cosB)
 T=-k_ang*(3.141592653589793238462643383279-ang_B)

if (sinB < 0.001) then
 sinB=0.001
end if

                ! Strain for two neighbors which are composing an angle
                test=(dl1-dl0)/dl0 !+(dx1**2+dz1**2)/2/dl0)/dl0
                test1=(dl2-dl0)/dl0 !+(dx2**2+dz2**2)/2/dl0)/dl0

                add_length=-((strain(i,j)-test)+(strain1(i,j)-test1))*para1*(-1)**(j+time)
                add_angle=(angle(i,j)-ang_B)*para2*(-1)**(j+time)
                add_angle2=(angle(i,j)-ang_B)*para2*(-1)**(j+time+1)
 

                angle(i,j)=ang_B
                strain(i,j)=test
                strain1(i,j)=test1

                if (sinB < 0.001) then
                        sinB=0.001
                end if

                f1_ang=-T/dl1-add_length/dl1
                f2_ang=-T/dl2-add_length/dl2

 ! f1_ang=-T/dl1
 ! f2_ang=-T/dl2

   dd1_1=dx1/dl1/sinB*cosB-dx2/dl2/sinB
   dd1_2=dy1/dl1/sinB*cosB-dy2/dl2/sinB
   dd1_3=dz1/dl1/sinB*cosB-dz2/dl2/sinB

   dd2_1=dx2/dl2/sinB*cosB-dx1/dl1/sinB
   dd2_2=dy2/dl2/sinB*cosB-dy1/dl1/sinB
   dd2_3=dz2/dl2/sinB*cosB-dz1/dl1/sinB

!if (ABS_d1/=0) then
!  dd1_10=(d1_10/ABS_d1-dd1_1)/dd1_1
!  dd1_20=(d1_20/ABS_d1-dd1_2)/dd1_2
!  dd1_30=(d1_30/ABS_d1-dd1_3)/dd1_3
!end if

                f(1,i,j)=f(1,i,j)+f1_ang*dd1_1-add_angle*dx1/dl1
                f(2,i,j)=f(2,i,j)+f1_ang*dd1_2-add_angle*dy1/dl1
                f(3,i,j)=f(3,i,j)+f1_ang*dd1_3-add_angle*dz1/dl1

                f(1,i,j+1)=f(1,i,j+1)-f1_ang*dd1_1-f2_ang*dd2_1+add_angle*dx1/dl1+add_angle2*dx2/dl2
                f(2,i,j+1)=f(2,i,j+1)-f1_ang*dd1_2-f2_ang*dd2_2+add_angle*dy1/dl1+add_angle2*dy2/dl2
                f(3,i,j+1)=f(3,i,j+1)-f1_ang*dd1_3-f2_ang*dd2_3+add_angle*dz1/dl1+add_angle2*dz2/dl2

                f(1,i,j+2)=f(1,i,j+2)+f2_ang*dd2_1-add_angle2*dx2/dl2
                f(2,i,j+2)=f(2,i,j+2)+f2_ang*dd2_2-add_angle2*dy2/dl2
                f(3,i,j+2)=f(3,i,j+2)+f2_ang*dd2_3-add_angle2*dz2/dl2
end do 


i=2
do j=1,str_n(i)-2

 dx1=(r(1,i,j)-r(1,i,j+1))
 dy1=(r(2,i,j)-r(2,i,j+1))
 dz1=(r(3,i,j)-r(3,i,j+1))

 dl1=sqrt(dx1*dx1+dy1*dy1+dz1*dz1)

 dx2=(r(1,i,j+2)-r(1,i,j+1))
 dy2=(r(2,i,j+2)-r(2,i,j+1))
 dz2=(r(3,i,j+2)-r(3,i,j+1))

 dl2=sqrt(dx2*dx2+dy2*dy2+dz2*dz2)

 dx3=(r(1,i,j+2)-r(1,i,j))
 dy3=(r(2,i,j+2)-r(2,i,j))
 dz3=(r(3,i,j+2)-r(3,i,j))

 dl3=sqrt(dx3*dx3+dy3*dy3+dz3*dz3)

 d1_10=(-dy1*dz2+dy2*dz1)
 d1_20=(dx1*dz2-dz1*dx2)
 d1_30=(-dx1*dy2+dx2*dy1)

 ABS_d1=sqrt(d1_10*d1_10+d1_20*d1_20+d1_30*d1_30)

 d1_10=(-dy1*dz2+dy2*dz1)/ABS_d1
 d1_20=(dx1*dz2-dz1*dx2)/ABS_d1
 d1_30=(-dx1*dy2+dx2*dy1)/ABS_d1


 td1_1=0
 td2_1=0
 td3_1=0

 cosB=(dx1*dx2+dy1*dy2+dz1*dz2)/dl1/dl2

 if (cosB >1) then 
 cosB=1
else if (cosB<-1) then 
 cosB=-1
end if

 sinB=sqrt(1-cosB*cosB)
 ang_B=acos(cosB)
 T=-k_ang*(3.141592653589793238462643383279-ang_B)


if (sinB < 0.001) then 
 sinB=0.001
end if 

                ! Strain for two neighbors which are composing an angle
                test=(dl1-dl0)/dl0!+(dx1**2+dz1**2)/2/dl0)/dl0
                test1=(dl2-dl0)/dl0 !+(dx2**2+dz2**2)/2/dl0)/dl0

                add_length=-((strain(i,j)-test)+(strain1(i,j)-test1))*para1*(-1)**(j+time)
                add_angle=(angle(i,j)-ang_B)*para2*(-1)**(j+time)
                add_angle2=(angle(i,j)-ang_B)*para2*(-1)**(j+time+1)

                angle(i,j)=ang_B
                strain(i,j)=test
                strain1(i,j)=test1

                if (sinB < 0.001) then
                        sinB=0.001
                end if

                f1_ang=-T/dl1-add_length/dl1
                f2_ang=-T/dl2-add_length/dl2

 ! f1_ang=-T/dl1
 ! f2_ang=-T/dl2

   dd1_1=dx1/dl1/sinB*cosB-dx2/dl2/sinB
   dd1_2=dy1/dl1/sinB*cosB-dy2/dl2/sinB
   dd1_3=dz1/dl1/sinB*cosB-dz2/dl2/sinB

   dd2_1=dx2/dl2/sinB*cosB-dx1/dl1/sinB
   dd2_2=dy2/dl2/sinB*cosB-dy1/dl1/sinB
   dd2_3=dz2/dl2/sinB*cosB-dz1/dl1/sinB
   
!if (ABS_d1/=0) then 
!  dd1_10=(d1_10/ABS_d1-dd1_1)/dd1_1
!  dd1_20=(d1_20/ABS_d1-dd1_2)/dd1_2
!  dd1_30=(d1_30/ABS_d1-dd1_3)/dd1_3
!end if 

                f(1,i,j)=f(1,i,j)+f1_ang*dd1_1-add_angle*dx1/dl1
                f(2,i,j)=f(2,i,j)+f1_ang*dd1_2-add_angle*dy1/dl1
                f(3,i,j)=f(3,i,j)+f1_ang*dd1_3-add_angle*dz1/dl1

                f(1,i,j+1)=f(1,i,j+1)-f1_ang*dd1_1-f2_ang*dd2_1+add_angle*dx1/dl1+add_angle2*dx2/dl2
                f(2,i,j+1)=f(2,i,j+1)-f1_ang*dd1_2-f2_ang*dd2_2+add_angle*dy1/dl1+add_angle2*dy2/dl2
                f(3,i,j+1)=f(3,i,j+1)-f1_ang*dd1_3-f2_ang*dd2_3+add_angle*dz1/dl1+add_angle2*dz2/dl2

                f(1,i,j+2)=f(1,i,j+2)+f2_ang*dd2_1-add_angle2*dx2/dl2
                f(2,i,j+2)=f(2,i,j+2)+f2_ang*dd2_2-add_angle2*dy2/dl2
                f(3,i,j+2)=f(3,i,j+2)+f2_ang*dd2_3-add_angle2*dz2/dl2


!  f(1,i,j)=f(1,i,j)+f1_ang*dd1_1!+td1_1
!  f(2,i,j)=f(2,i,j)+f1_ang*dd1_2!+td2_1
!  f(3,i,j)=f(3,i,j)+f1_ang*dd1_3!+td3_1

!  f(1,i,j+1)=f(1,i,j+1)-f1_ang*dd1_1-f2_ang*dd2_1-td1_1
!  f(2,i,j+1)=f(2,i,j+1)-f1_ang*dd1_2-f2_ang*dd2_2-td2_1
!  f(3,i,j+1)=f(3,i,j+1)-f1_ang*dd1_3-f2_ang*dd2_3-td3_1

!  f(1,i,j+2)=f(1,i,j+2)+f2_ang*dd2_1!+td1_1
!  f(2,i,j+2)=f(2,i,j+2)+f2_ang*dd2_2!+td2_1
!  f(3,i,j+2)=f(3,i,j+2)+f2_ang*dd2_3!+td3_1

end do


call interaction 
end subroutine 





subroutine integration 

use consts
use root
use var

! implicit integer (A-Z)
real dx, dy, dz, dl_,dr1,dr2,dr3
real dx1, dy1, dz1, dx2, dy2, dz2
real dl1, dl2, dl3,cosB,ang_B
real T, f1_ang, f2_ang, d1_1, d1_2, d1_3, d2_1, d2_2, d2_3
real td1_1, td1_2, td1_3, ABS_td
real dd1_1, dd1_2, dd1_3, dd2_1, dd2_2, dd2_3, dd3_1, dd3_2, dd3_3
real ABS_d1, ABS_d2, L_lj, epsilon, sig, ABS_d3
real eps_, sig_,delt,Sum_u_s2, Sum_v_s2, Sum_uv,op_x,op_y,op_z
integer i,j

 delt= 9.644*dt/mass*1000/2     !dt**2/mass


do i=1,n_root
do j=3,str_n(i)-2

 r(1,i,j)=r(1,i,j)+(dt*v(1,i,j)+f(1,i,j)*delt*dt)
 r(2,i,j)=r(2,i,j)+(dt*v(2,i,j)+f(2,i,j)*delt*dt)
 r(3,i,j)=r(3,i,j)+(dt*v(3,i,j)+f(3,i,j)*delt*dt)

 v(1,i,j)=v(1,i,j)+(f(1,i,j))*delt
 v(2,i,j)=v(2,i,j)+(f(2,i,j))*delt
 v(3,i,j)=v(3,i,j)+(f(3,i,j))*delt
end do 
end do 

call Calcul_F



do i=1,n_root
do j=3,str_n(i)-2

 v(1,i,j)=v(1,i,j)+(f(1,i,j))*delt
 v(2,i,j)=v(2,i,j)+(f(2,i,j))*delt
 v(3,i,j)=v(3,i,j)+(f(3,i,j))*delt

 f0(1,i,j)=f(1,i,j)
 f0(2,i,j)=f(2,i,j)
 f0(3,i,j)=f(3,i,j)
end do
end do 

end subroutine


subroutine initial1

 use consts
 use root
 use var 

 implicit integer (A-Z) 

 real :: test(2,2)
 real sum_x, sum_y, sum_z, sum_2
 real T0, c1, c2, the, phi, om 
 integer SEED,k,l

! do i=1,n_root
 i=1
 Natom=Natom+1
 str_n(i)=str_n(i)+1

 r(1,i,str_n(i))=0
 r(2,i,str_n(i))=dl0*(str_n(i)-1)
 r(3,i,str_n(i))=0

 dr11(str_n(i))=0
 dr22(str_n(i))=r(2,i,str_n(i))
 dr33(str_n(i))=0

 v(1,i,str_n(i))=0
 v(2,i,str_n(i))=0
 v(3,i,str_n(i))=0

 f(1,i,str_n(i))=0
 f(2,i,str_n(i))=0
 f(3,i,str_n(i))=0
end subroutine

subroutine initial2

 use consts
 use root
 use var 

 implicit integer (A-Z) 

 real :: test(2,2)
 real sum_x, sum_y, sum_z, sum_2
 real T0, c1, c2, the, phi, om 
 integer SEED,k,l
 i=2
 Natom=Natom+1
 str_n(i)=str_n(i)+1
 r(1,i,str_n(i))=0!-280/2+dl0*(str_n(i)-1)
 r(2,i,str_n(i))=0!Lt0
 r(3,i,str_n(i))=0!15*cos(r(1,i,str_n(i))/140*Pi/2)
 v(1,i,str_n(i))=0
 v(2,i,str_n(i))=0
 v(3,i,str_n(i))=0
 f(1,i,str_n(i))=0
 f(2,i,str_n(i))=0
 f(3,i,str_n(i))=0

!end do

end subroutine 


SUBROUTINE init_random_seed()
   INTEGER :: i, n, clock
   INTEGER, DIMENSION(:), ALLOCATABLE :: seed
   call random_seed          
   CALL RANDOM_SEED(size = n)
   ALLOCATE(seed(n))
          
   CALL SYSTEM_CLOCK(COUNT=clock)
          
   seed = clock + 37 * (/ (i - 1, i = 1, n) /)
   CALL RANDOM_SEED(PUT = seed)
         
   DEALLOCATE(seed)
END SUBROUTINE


subroutine create_atom

  use consts
  use root
  use var

  implicit integer (A-Z)
  real r_eps, length, omega, c1, c2,A,B, the0,AA
  real :: test(2,2) 
  
do i=1,n_root
 Natom=Natom+1
 str_n(i)=str_n(i)+1

 r(1,i,str_n(i))=root_loc(i,1)
 r(2,i,str_n(i))=0
 r(3,i,str_n(i))=root_loc(i,2)

 v(1,i,str_n(i))=0
 v(2,i,str_n(i))=0
 v(3,i,str_n(i))=0

 f(1,i,str_n(i))=0
 f(2,i,str_n(i))=0
 f(3,i,str_n(i))=0
end do

k=str_n(i-1)
l=1
!call velocityS(k,l)
end subroutine create_atom


subroutine velocityS(k,l)

 use consts
 use root
 use var 

 integer i,k,j,l 
 real a,b,c,T
 real sum_x, sum_y, sum_z, sum_2
! implicit integer (A-Z) 

j=k

    sum_x=0
    sum_y=0
    sum_z=0

  do i=1,n_root
     sum_x=sum_x+v(1,i,j)
     sum_y=sum_y+v(2,i,j)
     sum_z=sum_z+v(3,i,j)
  end do 

! velocity scale

  sum_x=sum_x/n_root
  sum_y=sum_y/n_root
  sum_z=sum_z/n_root

  v(1,i,j)=v(1,i,j)-sum_x
  v(2,i,j)=v(2,i,j)-sum_y
  v(3,i,j)=v(3,i,j)-sum_z

  sum_2=0
  do i=1,n_root
     sum_2=sum_2+v(1,i,j)**2+v(3,i,j)**2 !+v(2,i,j)**2
  end do 

     T=sum_2*mass/n_root/(kb*1e-4/mu)/3
     write(*,*) '__',k,'measured T is',T,'setted T is',Temp, 'scaling factor',sqrt(Temp/T)     
    ! T=Temp

  do i=1,n_root
     a=v(1,i,j)*sqrt(Temp/T)
     b=v(2,i,j)*sqrt(Temp/T)+sum_y
     c=v(3,i,j)*sqrt(Temp/T)

  end do 

end subroutine  


subroutine interaction

use consts
use root
use var

real ddx,ddy,ddz,ddl
real a1,a2,a3,b1,b2,b3,aa1,aa2,aa3,bb1,bb2,bb3
real A,B,C,AA,BB,CC,s,t,testA,testB,sig, eps_
real dd1,dd2,dd3,f_dd,dd


sig=12 !.46811
eps_=0.0028735/2
d_cut=100


do i=1,n_root
do ii=i+1,n_root
   do j=1,str_n(i)-1
   do jj=1,str_n(ii)-1

      s=0
      t=0

      dx=-r(1,i,j)+r(1,i,j+1)
      dy=-r(2,i,j)+r(2,i,j+1)
      dz=-r(3,i,j)+r(3,i,j+1)

      ddx=-r(1,ii,jj)+r(1,ii,jj+1)
      ddy=-r(2,ii,jj)+r(2,ii,jj+1)
      ddz=-r(3,ii,jj)+r(3,ii,jj+1)

      b1=r(1,i,j)
      b2=r(2,i,j)
      b3=r(3,i,j)

      bb1=r(1,ii,jj)
      bb2=r(2,ii,jj)
      bb3=r(3,ii,jj)

      A=(dx*dx+dy*dy+dz*dz)
      B=dx*ddx+dy*ddy+dz*ddz
      C=r(1,i,j)*dx-r(1,ii,jj)*dx+r(2,i,j)*dy-r(2,ii,jj)*dy+r(3,i,j)*dz-r(3,ii,jj)*dz

      AA=B
      BB=(ddx*ddx+ddy*ddy+ddz*ddz)
      CC=-r(1,i,j)*ddx+r(1,ii,jj)*ddx-r(2,i,j)*ddy+r(2,ii,jj)*ddy-r(3,i,j)*ddz+r(3,ii,jj)*ddz

      testA=A*BB-AA*B
      testB=AA*B-A*BB


         s=0.5
         t=0.5
         dd1=(r(1,i,j)+r(1,i,j+1))/2-(r(1,ii,jj)+r(1,ii,jj+1))/2
         dd2=(r(2,i,j)+r(2,i,j+1))/2-(r(2,ii,jj)+r(2,ii,jj+1))/2
         dd3=(r(3,i,j)+r(3,i,j+1))/2-(r(3,ii,jj)+r(3,ii,jj+1))/2
         dd=sqrt(dd1**2+dd2**2+dd3**2)


           if (dd <= d_cut) then
              f_dd=24*eps_*(-2*(sig/(dd))**12+(sig/(dd))**6)/(dd)
           else if (dd <= 1) then 
              dd=1
              f_dd=24*eps_*(-2*(sig/(dd))**12+(sig/(dd))**6)/(dd)
           else 
              f_dd=0
           endif

           f(1,i,j)=f(1,i,j)-f_dd*(1-s)*dd1/dd
           f(2,i,j)=f(2,i,j)-f_dd*(1-s)*dd2/dd
           f(3,i,j)=f(3,i,j)-f_dd*(1-s)*dd3/dd

           f(1,i,j+1)=f(1,i,j+1)-f_dd*s*dd1/dd
           f(2,i,j+1)=f(2,i,j+1)-f_dd*s*dd2/dd
           f(3,i,j+1)=f(3,i,j+1)-f_dd*s*dd3/dd

           f(1,ii,jj)=f(1,ii,jj)+f_dd*(1-t)*dd1/dd
           f(2,ii,jj)=f(2,ii,jj)+f_dd*(1-t)*dd2/dd
           f(3,ii,jj)=f(3,ii,jj)+f_dd*(1-t)*dd3/dd

           f(1,ii,jj+1)=f(1,ii,jj+1)+f_dd*t*dd1/dd
           f(2,ii,jj+1)=f(2,ii,jj+1)+f_dd*t*dd2/dd
           f(3,ii,jj+1)=f(3,ii,jj+1)+f_dd*t*dd3/dd

 

end do
end do
end do
end do

end subroutine interaction
