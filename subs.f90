MODULE subs

  use constants, only: dp

  implicit none

CONTAINS

  ! performs rotation Rz(phi)*Ry(theta)*v -> v
  ! where the angles phi and theta come from u
  SUBROUTINE rotate_as(v, u)

    DOUBLE PRECISION, INTENT(INOUT) :: v(3)
    DOUBLE PRECISION, INTENT(IN) :: u(3)

    DOUBLE PRECISION :: vt(3)
    DOUBLE PRECISION :: r, rho, sint, cost, sinp, cosp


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

  END SUBROUTINE rotate_as



  ! converts (v_x,v_y,v_z) to (v_r, v_theta, v_phi)
  FUNCTION Vxyz_to_Vrtp(v, x)

    DOUBLE PRECISION :: Vxyz_to_Vrtp(3)
    DOUBLE PRECISION, INTENT(IN) :: v(3), x(3)

    DOUBLE PRECISION :: r, rho

    r = sqrt(sum(x(:)**2))
    rho = sqrt(sum(x(1:2)**2))
    
    Vxyz_to_Vrtp(1) = (x(1)*v(1)+x(2)*v(2)+x(3)*v(3))/r
    Vxyz_to_Vrtp(2) = (x(3)*(x(1)*v(1)+x(2)*v(2))-rho**2*v(3))/(r*rho)
    Vxyz_to_Vrtp(3) = (-x(2)*v(1)+x(1)*v(2))/rho
    
  END FUNCTION Vxyz_to_Vrtp




  

  !
  ! read_txt_array: reads text file and return array
  !   return 2d array
  !   skip lines that begin with '#'
  !   can skip rows at beginning of file by setting skip_rows
  !
  subroutine ReadTxtArray(filename, data, skip_rows)

    character(len=*), intent(in) :: filename              ! filename
    real(dp), allocatable, intent(inout) :: data(:,:)     ! real(dp), allocatable, (:,:), returned array
    integer, optional, intent(in) :: skip_rows            ! int, optional, number of rows to skip at beginning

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
    if (present(skip_rows)) then
       do i = 1,skip_rows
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
    if (present(skip_rows)) then
       do i = 1,skip_rows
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


END MODULE subs
