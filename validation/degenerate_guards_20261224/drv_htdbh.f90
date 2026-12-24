program drv
implicit none
include 'PRGPRM.f90'
include 'COEFFS.f90'
integer is,ih
real d,h
ht1=4.5; ht2=-6.0; 
do is=1,maxsp-1
 do ih=50,3000
  h=ih*0.1; d=0.
  call htdbh(909,is,d,h,1)
  write(*,'(i4,f7.1,1x,z8.8,1x,g13.6)') is,h,transfer(d,1),d
 enddo
enddo
end
subroutine dbchk(debug,name,n,icyc)
logical debug
character*(*) name
integer n,icyc
debug=.false.
end
