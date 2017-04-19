
!
!>  \brief some useful utility functions
!
module subs

  use constants, only: dp

  implicit none

contains

  !>  \brief performs rotation Rz(phi)*Ry(theta)*v -> v where the angles phi and theta come from u
  !
  !>  used to rotate a velocity vector (created at the north pole)
  !>  to a point of the surface of a sphere (described by vectory u)
  subroutine rotate_as(v, u)

    real(dp), intent(inout) :: v(3)   !< vector to be rotated
    real(dp), intent(in) :: u(3)      !< vector describing rotation

    real(dp) :: vt(3)
    real(dp) :: r, rho, sint, cost, sinp, cosp


    r = sqrt(sum(u(:)**2))
    rho = sqrt(sum(u(1:2)**2))

    sint = rho/r
    cost = u(3)/r
    sinp = u(2)/rho
    cosp = u(1)/rho

    ! rotate about y by theta
    vt(1) = cost*v(1) + sint*v(3)
    vt(2) = v(2)
    vt(3) = -sint*v(1) + cost*v(3)

    ! rotate about z by phi
    v(1) = cosp*vt(1) - sinp*vt(2)
    v(2) = sinp*vt(1) + cosp*vt(2)
    v(3) = vt(3)

!!$    vt = v
!!$    v(1) = cosp*cost*vt(1) - sinp*vt(2) + cosp*sint*vt(3)
!!$    v(2) = sinp*cost*vt(1) + cosp*vt(2) + sinp*sint*vt(3)
!!$    v(3) = -sint*vt(1) + cost*vt(3)

  end subroutine rotate_as


  !
  !> brief converts (v_x,v_y,v_z) to (v_r, v_theta, v_phi)
  !
  function Vxyz_to_Vrtp(v, x)

    real(dp) :: Vxyz_to_Vrtp(3)
    real(dp), intent(IN) :: v(3), x(3)

    real(dp) :: r, rho

    r = sqrt(sum(x(:)**2))
    rho = sqrt(sum(x(1:2)**2))
    
    Vxyz_to_Vrtp(1) = (x(1)*v(1)+x(2)*v(2)+x(3)*v(3))/r
    Vxyz_to_Vrtp(2) = (x(3)*(x(1)*v(1)+x(2)*v(2))-rho**2*v(3))/(r*rho)
    Vxyz_to_Vrtp(3) = (-x(2)*v(1)+x(1)*v(2))/rho
    
  end function Vxyz_to_Vrtp



  !
  !> \brief find index of subrange in array
  !>
  !>  adapted from numerical recipes in fortran
  !>
  !> \return index j, st xx_{j} <= x <= xx_{j+1}
  !
  integer function locate(xx,x)

    real(dp), dimension(:), intent(in) :: xx   !< sorted array
    real(dp), intent(in) :: x                  !< target value
    
    integer :: n,jl,jm,ju
    logical :: ascnd

    n=size(xx)
    ascnd = (xx(n) >= xx(1))
    jl=0
    ju=n+1
    do
       if (ju-jl <= 1) exit
       jm=(ju+jl)/2
       if (ascnd .eqv. (x >= xx(jm))) then
          jl=jm
       else
          ju=jm
       end if
    end do
    if (x == xx(1)) then
       locate=1
    else if (x == xx(n)) then
       locate=n-1
    else
       locate=jl
    end if
  end function locate



  !>
  !>  \brief polynomial interpolation routine
  !>
  !>  y = lagrange interpolation of pairs (xa,ya) at x
  !>  dy = an error estimate
  !>  n = size(xa), should not excede ~10 or risk Runge ringing
  !>    adapted from numerical recipes in fortran
  !> 
  subroutine polint(xa, ya, x, y, dy)

    real(dp), dimension(:), intent(in) :: xa   !< x vlaue
    real(dp), dimension(:), intent(in) :: ya   !< y value
    real(dp), intent(in) :: x    !< x value
    real(dp), intent(out) :: y   !< interpolation
    real(dp), intent(out) :: dy  !< an error estimate

    integer, dimension(1) :: nl
    integer :: m, n, ns
    real(dp), dimension(size(xa)) :: ho
    real(dp), dimension(size(xa)) :: c, d, den

    !
    n = size(xa)
    c=ya
    d=ya
    ho=xa-x
    nl=MINLOC(ABS(x-xa))
    ns=nl(1)
    y=ya(ns)
    ns=ns-1
    do m=1,n-1
       den(1:n-m)=ho(1:n-m)-ho(1+m:n)
       if (ANY(den(1:n-m) == 0.0_dp)) then
          write(*,*) 'polint: calculation failure'
          stop "polint: calculation failure"
       end if
       den(1:n-m)=(c(2:n-m+1)-d(1:n-m))/den(1:n-m)
       d(1:n-m)=ho(1+m:n)*den(1:n-m)
       c(1:n-m)=ho(1:n-m)*den(1:n-m)
       if (2*ns < n-m) then
          dy=c(ns+1)
       else
          dy=d(ns)
          ns=ns-1
       end if
       y=y+dy
    end do
  end subroutine polint


  
  !
  !> \brief interpolate from (xa, ya) to (xnew)
  !
  subroutine interp(xa, ya, xnew, ynew, opt_method)

    real(dp), dimension(:), intent(in) :: xa   !< x data
    real(dp), dimension(:), intent(in) :: ya   !< y date
    real(dp), intent(in) :: xnew               !< new x value
    real(dp), intent(out) :: ynew              !< interpolated y value at xnew
    character, optional, intent(in) :: opt_method  !< interpolation method (polint4, linear)

    integer :: i, j, m, ndata
    real(dp) :: dy
    character(len=16) :: method

    ndata = size(xa)

    if (xnew < xa(1) .or. xnew > xa(ndata)) then
       stop "subs::interp: xnew is out of range"
    endif

    method = "polint4"
    if (present(opt_method)) method = opt_method
    
    select case(method)
       
    case ('polint4')
       m = 4
       i = locate(xa, xnew)
       j = min(max(i-(m-1)/2, 1), ndata+1-m)
       call polint(xa(j:j+m-1), ya(j:j+m-1), xnew, ynew, dy)

    case ('linear')
       i = locate(xa, xnew)
       ynew = ya(i) + ((xa(i+1)-xa(i))*(xnew-xa(i)))*(ya(i+1)-ya(i))

    case default
       stop "subs::interp: method not recognize"
    end select

  end subroutine interp


  !>
  !> \brief Computes quadrature points and weights for Guass-Legendre quadrature method
  !>
  !>  Given the lower and upper limits of integration x1 and x2, and given n, this routine
  !>  returns arrays x and w of length n, containg the abscissas and weights of the Gauss-Legendre
  !>  N-point quadrature formula.
  !>
  subroutine gauleg(x1, x2, x, w)

    use constants, only: pi

    real(dp), intent(in) :: x1, x2
    real(dp), intent(out), dimension(:) :: x, w

    real(dp), parameter :: eps = 3.e-14_dp
    integer :: n, m, i, j
    real(dp) :: xm, xl, z, p1, p2, p3, pp, z1

    n = size(x)
    m = (n+1)/2
    xm = 0.5_dp*(x2+x1)
    xl = 0.5_dp*(x2-x1)

    do i = 1, m
       z = cos(pi*(i-0.25_dp)/(n+0.5_dp))
       z1 = x1
       pp = 1.0_dp   ! stop warning message
       do while (abs(z-z1) > eps)
          p1 = 1.0_dp
          p2 = 0.0_dp
          do j = 1, n
             p3 = p2
             p2 = p1
             p1 = (((((2.0_dp * j) - 1.0_dp) * z) * p2) - ((j - 1.0_dp) * p3)) / j
          end do
          pp = (n * ((z * p1) - p2)) / ((z * z) - 1.0_dp)
          z1 = z
          z = z1 - (p1 / pp)
       enddo
       x(i) = xm - (xl * z)
       x((n + 1) - i) = xm + (xl * z)
       w(i) = (2.0_dp * xl) / (((1.0_dp - (z * z)) * pp) * pp)
       w((n + 1) - i) = w(i)
    end do

    return
  end subroutine gauleg



  !
  ! read_txt_array: reads text file and return array
  !   return 2d array
  !   skip lines that begin with '#'
  !   can skip rows at beginning of file by setting skip_rows
  !
  subroutine ReadTxtArray(filename, data, skiprows)

    character(len=*), intent(in) :: filename              ! filename
    real(dp), allocatable, intent(inout) :: data(:,:)     ! real(dp), allocatable, (:,:), returned array
    integer, optional, intent(in) :: skiprows            ! int, optional, number of rows to skip at beginning

    character(len=1028) :: line

    integer :: i, n, io
    integer :: nrow, ncol

    ! open file
    open(unit=100, file=filename, status="old", action="read", iostat=io)
    if (io /= 0) then
       stop "error in parse: couldn't open par file"
    endif

    ! read through file, get ncols and nrows
    nrow = 0
    ncol = 0
    if (present(skiprows)) then
       do i = 1,skiprows
          read(100,*) line
       enddo
    endif
    do
       read(100,'(A)', iostat=io) line
       if (io > 0) then
          write(*,*) "something went wrong reading hitran file", filename
          stop
       else if (io < 0) then
          !write(*,*) "got to end of file, nline = ", nl
          exit
       else
          if (line (1:1) /= "#") then
             nrow = nrow + 1
             n = nitems(line)
             if (ncol == 0) ncol = n
             if (ncol /= n) stop "in read_txt_array: ncol is not constant"
          endif
       endif
    enddo

    ! 
    if (allocated(data)) deallocate(data)
    allocate(data(nrow,ncol))

    ! read through file, get data
    rewind(100)
    if (present(skiprows)) then
       do i = 1,skiprows
          read(100,*) line
       enddo
    endif
    nrow = 0
    do
       read(100,'(A)', iostat=io) line
       if (io > 0) then
          write(*,*) "something went wrong reading hitran file", filename
          stop
       else if (io < 0) then
          !write(*,*) "got to end of file, nline = ", nl
          exit
       else
          if (line (1:1) /= "#") then
             nrow = nrow + 1
             read(line,*) data(nrow,:)
          endif
       endif
    enddo

    close(100)
    return

  end subroutine ReadTxtArray

  
  !
  !>  \brief Reads a 2D array from a text file
  !>
  !>  Reads an arbitrary sized 2-D from a text file.
  !>  It parses through the file to determine the number of rows and columns,
  !>    and ensures that the array in rectangular.
  !>  Then it allocates an array of the needed size, reads it in and returns.
  !>  - skip lines that begin with '#'
  !>  - can skip rows at beginning of file by setting skip_rows
  !
  subroutine read_txt_array(filename, data, opt_skip_nlines, opt_header_line)

    character(len=*), intent(in) :: filename              !< name of the file
    real(dp), allocatable, intent(inout) :: data(:,:)     !< returned array
    integer, optional, intent(in) :: opt_skip_nlines            !< number of rows to skip at beginning
    character(len=*), optional, intent(out) :: opt_header_line  !< return line just below skip_rows

    character(len=1028) :: line

    integer :: i, n, io, ierr
    integer :: nrow, ncol

    ! open file
    open(unit=100, file=filename, status="old", action="read", iostat=ierr)
    if (ierr /= 0) stop "subs::read_txt_array: couldn't open file"

    ! read through file, get ncols and nrows
    nrow = 0
    ncol = 0
    if (present(opt_skip_nlines)) then
       do i = 1, opt_skip_nlines
          read(100,'(A)') line
       enddo
    endif
    if (present(opt_header_line)) then
       read(100,'(A)') opt_header_line
    endif
    do
       read(100,'(A)', iostat=io) line
       if (io > 0) then
          stop "subs::read_txt_array: something went wrong reading  file"
       else if (io < 0) then
          !write(*,*) "got to end of file, nline = ", nl
          exit
       else
          if (line (1:1) /= "#") then
             nrow = nrow + 1
             n = nitems(line)
             if (ncol == 0) ncol = n
             if (ncol /= n) then
                stop "subs::read_txt_array: ncol is not constant"
             end if
          endif
       endif
    enddo

    ! 
    if (allocated(data)) deallocate(data)
    allocate( data(nrow,ncol), stat=ierr)
    if (ierr /= 0) stop "subs::read_txt_array: couldn't allocate data"

    ! read through file, get data
    rewind(100)
    if (present(opt_skip_nlines)) then
       do i = 1, opt_skip_nlines
          read(100,'(A)') line
       enddo
    endif
    if (present(opt_header_line)) then
       read(100,'(A)') opt_header_line
    endif
    nrow = 0
    do
       read(100,'(A)', iostat=io) line
       if (io > 0) then
          stop "subs::read_txt_array: something went wrong reading  file"
       else if (io < 0) then
          !write(*,*) "got to end of file, nline = ", nl
          exit
       else
          if (line (1:1) /= "#") then
             nrow = nrow + 1
             read(line,*) data(nrow,:)
          endif
       endif
    enddo

    close(100)
    return

  end subroutine read_txt_array


  !
  ! number of space-separated items in a line
  !
  integer function nitems(line)

    character :: line*(*)    
    logical :: back
    integer :: length, k

    back = .true.        
    length = len_trim(line)    
    k = max( index(line(1:length), ' ', back), index(line(1:length), ',', back))
    if (k == 0) then
       nitems = 0
       return
    end if

    nitems = 1
    do 
       ! starting with the right most blank space, 
       ! look for the next non-space character down
       ! indicating there is another item in the line
       do
          if (k <= 0) exit
          !if (line(k:k) == ' ') then
          if (line(k:k) == ' ' .or. line(k:k) == ',') then
                k = k - 1
             cycle
          else
             nitems = nitems + 1
             exit
          end if
       end do

       ! once a non-space character is found,
       ! skip all adjacent non-space character
       do
          if ( k<=0 ) exit
          !if (line(k:k) /= ' ') then
          if (line(k:k) /= ' ' .and. line(k:k) /= ',') then
             k = k - 1
             cycle
          end if
          exit
       end do

       if (k <= 0) exit

    end do
  end function nitems


end module subs
