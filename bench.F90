program benchmark
  use kernels, only: dp,ci,nq,pi,energy,hand
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
#ifdef WITH_ENZYME
  interface
    subroutine autodiff(x,ex,images,quad,n,l,g) bind(C,name='autodiff')
      import dp,ci,nq
      integer(ci), value :: n,l
      real(dp), intent(in) :: x(21),ex(4),images(3,n),quad(2,nq)
      real(dp), intent(out) :: g(21)
    end subroutine
  end interface
#endif
  integer, parameter :: cases(5)=[1,8,64,256,615], nrepeat=5
  integer :: l,n,c,i,j,k,rep,mode,it,loops,lo,hi,ncase,case_lo,case_hi
  real(dp) :: x(21),xp(21),ex(4),quad(2,nq),g(21),fd(21),ad(21),eps,v,err,rel,chk
  real(dp) :: dt(3),times(nrepeat),start,stop,scale
  real(dp), allocatable :: images(:,:)
  character(40) :: arg
  lo=0; hi=3; case_lo=1; case_hi=5
  if(command_argument_count()>=1) then
    call get_command_argument(1,arg); read(arg,*) lo; hi=lo
  end if
  if(command_argument_count()>=2) then
    call get_command_argument(2,arg); read(arg,*) ncase
    case_lo=0
    do c=1,size(cases)
      if(cases(c)==ncase) case_lo=c
    end do
    if(case_lo==0) error stop 'n must be 1,8,64,256,615'
    case_hi=case_lo
  end if
  if(lo<0.or.hi>3) error stop 'l must be 0..3'
  ex=[0.73_dp,1.12_dp,0.61_dp,0.92_dp]
  x=0; x(1:12)=[0.2_dp,0.4_dp,-0.1_dp,-0.3_dp,0.1_dp,0.2_dp, &
                  0.9_dp,-0.4_dp,0.6_dp,0.6_dp,0.2_dp,0.1_dp]
  call quadrature(quad)
  print '(a)', 'l,n,energy,fd_scaled_max,ad_scaled_max,translation_residual,primal_us,hand_us,enzyme_us,enzyme_over_hand'
  do l=lo,hi
    do c=case_lo,case_hi
      n=cases(c); allocate(images(3,n))
      ! Deterministic ordered translations from a non-orthogonal lattice.
      call lattice(n,images)
      call hand(x,ex,images,quad,n,l,g)
      v=energy(x,ex,images,quad,n,l)
      do i=1,21
        eps=2.0e-5_dp; xp=x; xp(i)=xp(i)+eps
        fd(i)=energy(xp,ex,images,quad,n,l)
        xp(i)=x(i)-eps
        fd(i)=(fd(i)-energy(xp,ex,images,quad,n,l))/(2*eps)
      end do
      scale=max(1.0_dp,maxval(abs(g)))
      err=maxval(abs(fd-g))/scale
      rel=-1
#ifdef WITH_ENZYME
      call autodiff(x,ex,images,quad,n,l,ad)
      rel=maxval(abs(ad-g))/scale
      if(.not.all(ieee_is_finite(ad)).or.rel>5e-9_dp) then
        print *, 'AD mismatch',l,n,rel
        do i=1,21
          print *,i,g(i),ad(i),fd(i)
        end do
        error stop 2
      end if
#endif
      if(.not.all(ieee_is_finite(g)).or..not.ieee_is_finite(v).or.err>2e-6_dp) then
        print *, 'FD mismatch',l,n,err
        do i=1,21
          print *,i,g(i),fd(i)
        end do
        error stop 1
      end if
      chk=maxval(abs(g(1:3)+g(4:6)+g(7:9)+g(10:12)))
      dt=-1
      do mode=1,3
#ifndef WITH_ENZYME
        if(mode==3) cycle
#endif
        loops=1
        do
          call trial(mode,loops,start,stop)
          if(stop-start>=0.03_dp.or.loops>=262144) exit
          loops=loops*2
        end do
        do rep=1,nrepeat
          call trial(mode,loops,start,stop)
          times(rep)=(stop-start)/loops*1e6_dp
        end do
        do i=1,nrepeat-1
          k=minloc(times(i:),dim=1)+i-1
          eps=times(i); times(i)=times(k); times(k)=eps
        end do
        dt(mode)=times((nrepeat+1)/2)
      end do
      print '(i0,",",i0,8(",",es16.8))',l,n,v,err,rel,chk,dt,merge(dt(3)/dt(2),-1.0_dp,dt(3)>0)
      deallocate(images)
    end do
  end do
contains
  subroutine trial(mode,loops,start,stop)
    integer,intent(in)::mode,loops
    real(dp),intent(out)::start,stop
    real(dp):: gg(21), val, xtrial(21), accumulator
    integer::it
    integer(kind=8):: t0,t1,rate
    accumulator=0
    call system_clock(t0,rate)
    do it=1,loops
      ! Small input change prevents loop-invariant-call elimination.
      xtrial=x; xtrial(1)=x(1)+real(mod(it,31),dp)*1e-8_dp
      select case(mode)
      case(1)
        val=energy(xtrial,ex,images,quad,n,l)
        accumulator=accumulator+val
      case(2)
        call hand(xtrial,ex,images,quad,n,l,gg)
        accumulator=accumulator+sum(gg**2)
#ifdef WITH_ENZYME
      case(3)
        call autodiff(xtrial,ex,images,quad,n,l,gg)
        accumulator=accumulator+sum(gg**2)
#endif
      end select
    end do
    call system_clock(t1)
    start=0; stop=real(t1-t0,dp)/real(rate,dp)
    if(.not.ieee_is_finite(accumulator)) error stop 'nonfinite timed result'
    ! Observable use, outside timed region.
    if(accumulator==huge(accumulator)) print *, accumulator
  end subroutine
  subroutine quadrature(q)
    real(dp),intent(out)::q(2,nq)
    real(dp):: z,zold,p0,p1,p2,d
    integer::i,j
    do i=1,nq
      z=cos(pi*(i-0.25_dp)/(nq+0.5_dp))
      do
        p0=1; p1=z
        do j=2,nq
          p2=((2*j-1)*z*p1-(j-1)*p0)/j; p0=p1; p1=p2
        end do
        d=nq*(z*p1-p0)/(z*z-1)
        zold=z; z=z-p1/d
        if(abs(z-zold)<4*epsilon(z)) exit
      end do
      q(1,i)=(z+1)/2; q(2,i)=1/((1-z*z)*d*d)
    end do
  end subroutine
  subroutine lattice(n,img)
    integer,intent(in)::n
    real(dp),intent(out)::img(3,n)
    integer::a,b,c,r,k
    real(dp), parameter :: h(3,3)=reshape([1.7_dp,0.1_dp,0.0_dp,0.3_dp,1.6_dp,0.2_dp,0.1_dp,0.3_dp,1.8_dp],[3,3])
    k=0
    do r=0,20
      do c=-r,r
        do b=-r,r
          do a=-r,r
            if(max(abs(a),abs(b),abs(c))/=r) cycle
            k=k+1; img(:,k)=matmul(h,real([a,b,c],dp))
            if(k==n) return
          end do
        end do
      end do
    end do
  end subroutine
end program
