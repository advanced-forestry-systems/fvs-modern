program drv
implicit none
character*10 ve(4); character*2 pr(2)
integer i,j,k,e,tl
real h,d,ld(21,3),bh(21),ll(20),lv(7,20),v(15),nlp,nls,h1,h2,up
data ve/'900CLKE129','900CLKE012','900CLKE316','900CLKE621'/, pr/'01','02'/
do k=1,4; do j=1,2; do i=60,300,5
 h=i; d=12.+i*0.08; ld=0;bh=0;ll=0;lv=0;v=0;h1=0;h2=0;up=0;nlp=0;nls=0;tl=0;e=0
 call r9clark(ve(k),1.0,9.0,4.0,d,h1,h2,h,ld,bh,ll,lv,v,1,1,1,0,1,pr(j),e,'F',up,tl,nlp,nls)
 write(*,'(a,1x,a,2f7.1,i4,f6.1,4f10.1)') ve(k),pr(j),d,h,e,nlp+nls,v(1),v(2),v(4),v(7)
enddo;enddo;enddo
end
