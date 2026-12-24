program drv
implicit none
include 'PRGPRM.f90'
include 'ARRAYS.f90'
include 'CONTRL.f90'
include 'PLOT.f90'
integer s,s0,s1,i,n
real tk,sk,tot,u(4)
integer, allocatable :: sd(:)
character*32 a
call getarg(1,a); read(a,*) s0
call getarg(2,a); read(a,*) s1
call random_seed(size=n); allocate(sd(n))
do s=s0,s1
  sd=s*7919+17; call random_seed(put=sd)
  do i=1,20; call random_number(u); enddo
  itrn=1+int(u(1)*25)
  avh=30.+u(2)*60.
  tot=0.
  do i=1,itrn
    call random_number(u)
    prob(i)=10.**(-2.+4.*u(1)); isp(i)=1+int(u(2)*(maxsp-1)); ht(i)=5.+u(3)*90.
    tot=tot+prob(i)
  enddo
  call random_number(u)
! half the cases use an ordinary kill, half ask for nearly the whole stand
  tk=tot*u(1)
  if(mod(s,2).eq.0) tk=tot*(1.-0.02*u(1)**4)
  sk=0.
  write(*,'(a,i9)') 'S',s; call flush(6)
  call varmrt(tk,.false.,sk)
  write(*,'(a,i9,3(1x,z8.8),2(1x,g14.7))') 'R',s,transfer(sk,1),transfer(sum(wk2(1:itrn)),1),transfer(prob(1),1),tk,sk
  call flush(6)
enddo
end
