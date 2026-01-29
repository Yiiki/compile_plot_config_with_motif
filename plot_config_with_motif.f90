program plot_config_with_motif
        implicit none
type motif_list_type
  integer*4 :: iat,imt ! iatom imotif
  real*8 :: err,rot(3,3)
  character*256 :: file
end type
type config
  integer*4 :: natom
  real*8 :: AL(3,3)
  integer*4,allocatable :: tatom(:),matom(:,:)
  real*8,allocatable :: xatom(:,:)
end type config
type rho_data
  integer*4 :: n1,n2,n3,nnodes_tmp
  real*8 :: AL(3,3)
  real*8,allocatable,dimension(:,:,:) :: rho
end type rho_data

character*256 :: fcfg
type(config) :: ac, bc
type(motif_list_type),allocatable :: mt(:)
integer*4 :: nloop
logical :: iqst
       inquire(file="atom.config", exist=iqst)
       if(iqst) then
               fcfg="atom.config"
       else
               call getarg(1,fcfg)
       endif
       call read_config(fcfg,ac)
       call read_motif_list("./",mt,nloop)
       call make_config()
       call write_config("plot_with_motif.config",ac)
       write(6,*) "input : ",trim(fcfg)
       write(6,*) "output: plot_with_motif.config"

contains
subroutine make_config
implicit none
integer*4 :: i
do i=1,nloop
ac%tatom(mt(i)%iat)=mt(i)%imt
end do
end subroutine            

function check_lines(ftmp) result (nline)
implicit none
character(len=*) ftmp
integer*4 :: nline,ios,new_unit
nline=0
open(newunit=new_unit,file=trim(ftmp))
rewind(new_unit)
do
read(new_unit,*,iostat=ios)
if(ios.ne.0) exit 
nline=nline+1
end do
close(new_unit)
end function

subroutine  read_motif_list(dirh, mrt, nloop)
implicit none
integer*4 :: natom, num_mot
character(len=*) :: dirh
type(motif_list_type),allocatable :: mrt(:)
integer*4 :: i,ipatch,ios,nline,nloop,new_unit
character*256 :: ftmp
logical :: skip_head
ftmp=trim(dirh)//"OUT.atom_motif.list"
call check_exist(ftmp)
nline=check_lines(ftmp)
if(mod(nline,5).eq.0) then
nloop=nline/5
skip_head=.false.
elseif(mod(nline,5).eq.1) then
nloop=(nline-1)/5
skip_head=.true.
else
write(6,*) "ERROR OUT.atom_motif.list lines!"
stop
end if
allocate(mrt(nloop))
open(newunit=new_unit,file=trim(ftmp))
rewind(new_unit)
if(skip_head) read(new_unit,*)
do ipatch=1,nloop
read(new_unit,*,iostat=ios) mrt(ipatch)%iat,mrt(ipatch)%imt,mrt(ipatch)%err
call check_ios(ios, "tag-469")
read(new_unit,*,iostat=ios) mrt(ipatch)%file
call check_ios(ios, "tag-471")
read(new_unit,*,iostat=ios) mrt(ipatch)%rot(1:3,1)
call check_ios(ios, "tag-473")
read(new_unit,*,iostat=ios) mrt(ipatch)%rot(1:3,2)
call check_ios(ios, "tag-475")
read(new_unit,*,iostat=ios) mrt(ipatch)%rot(1:3,3)
call check_ios(ios, "tag-477")
! if(mrt(ipatch)%iat.ne.ipatch) then
!   write(6,*) "this is NOT a full patching, which this code relies on, stop"
!   stop
! end if
! mrt(ipatch)%imt = find_string(mot_list, mrt(ipatch)%file)
! if(mrt(ipatch)%imt.eq.0) then
!   write(6,*) "error, not found ", trim(mrt(ipatch)%file)
!   stop
! end if
end do
close(new_unit)
end subroutine read_motif_list

function find_string(arr, tgt   ) result(pos)
    implicit none
    integer*4 :: pos
    character(len=*), intent(in) :: arr(:)
    character(len=*), intent(in) :: tgt   
    integer :: i
    
    pos = 0  ! 未找到返回 0（Fortran 习惯）
    
    do i = 1, size(arr)
        if (trim(adjustl(arr(i))) == trim(adjustl(tgt   ))) then
            pos = i
            exit  ! 或者用 return
        end if
    end do
end function find_string

subroutine check_ios(ios,tag)
implicit none
integer*4 :: ios
character(len=*) :: tag
if(ios.ne.0) then
  write(6,*) "ERROR! ", trim(tag)
  stop
end if
end subroutine check_ios

subroutine check_exist(file)
implicit none
character(len=*) :: file
logical :: iqst
inquire(file=trim(file),exist=iqst)
if(.not.iqst) then 
write(6,*) "file ", trim(file), " not exist, quit"
stop
end if
end subroutine check_exist

subroutine read_config(file,cfg)
implicit none
integer*4 :: new_unit,iatom
character(len=*) :: file
type(config) :: cfg
logical :: iqst
call check_exist(file)
open(newunit=new_unit,file=trim(file))
rewind(new_unit)
read(new_unit,*) cfg%natom
read(new_unit,*) ! "LATTICE"
read(new_unit,*) cfg%AL(:,1)
read(new_unit,*) cfg%AL(:,2)
read(new_unit,*) cfg%AL(:,3)
read(new_unit,*) ! "POSITION"
allocate(cfg%tatom(cfg%natom))
allocate(cfg%matom(3,cfg%natom))
allocate(cfg%xatom(3,cfg%natom))
do iatom=1,cfg%natom
read(new_unit,*) cfg%tatom(iatom),cfg%xatom(1:3,iatom),cfg%matom(1:3,iatom)
end do
close(new_unit)
end subroutine read_config

subroutine write_config(file,cfg)
implicit none
integer*4 :: new_unit,iatom
character(len=*) :: file
type(config) :: cfg
open(newunit=new_unit,file=trim(file))
rewind(new_unit)
write(new_unit,*) cfg%natom
write(new_unit,*) "LATTICE"
write(new_unit,'(1x,3F15.8)') cfg%AL(1:3,1)
write(new_unit,'(1x,3F15.8)') cfg%AL(1:3,2)
write(new_unit,'(1x,3F15.8)') cfg%AL(1:3,3)
write(new_unit,'(A)') "POSITION"
do iatom=1,cfg%natom
  write(new_unit,131) cfg%tatom(iatom),cfg%xatom(1:3,iatom),cfg%matom(1:3,iatom) 
end do
close(new_unit)
131 format(1x,I3,3F15.8,3(1x,I1))

end subroutine write_config

subroutine write_rho(file,p)
implicit none
character(len=*) :: file
type(rho_data) :: p
integer*4 :: n1,n2,n3,nnodes_tmp,nr_n,iread,i,j,k,ii,jj
real*8 :: AL(3,3)
real*8,allocatable :: vr0(:,:,:),vr_tmp(:)
nnodes_tmp=p%nnodes_tmp
n1=p%n1
n2=p%n2
n3=p%n3
AL=p%AL     
allocate(vr0(n1,n2,n3))
vr0=p%rho
open(13,file=trim(adjustl(file)),form="unformatted")
rewind(13)
write(13) n1,n2,n3,nnodes_tmp
write(13) AL
nr_n=(n1*n2*n3)/nnodes_tmp
allocate(vr_tmp(nr_n))
do iread=1,nnodes_tmp
   do ii=1,nr_n
      jj=ii+(iread-1)*nr_n
      i=(jj-1)/(n2*n3)+1
      j=(jj-1-(i-1)*n2*n3)/n3+1
      k=jj-(i-1)*n2*n3-(j-1)*n3
      vr_tmp(ii)=vr0(i,j,k)
   enddo
   if(iread.eq.1) then
   write(6,*) "vr_tmp first 9 "
   write(6,'(3(E14.7,1x))') vr_tmp(1:3)
   write(6,'(3(E14.7,1x))') vr_tmp(4:6)
   write(6,'(3(E14.7,1x))') vr_tmp(7:9)
   endif
   write(13) vr_tmp
enddo
close(13)
deallocate(vr0)
deallocate(vr_tmp)
end subroutine write_rho

subroutine read_rho(file,p)
implicit none
character(len=*) :: file
type(rho_data) :: p
integer*4 :: n1,n2,n3,nnodes_tmp,nr_n,iread,i,j,k,ii,jj
real*8 :: AL(3,3)
real*8,allocatable :: vr0(:,:,:),vr_tmp(:)
open(11,file=trim(adjustl(file)),form="unformatted")
rewind(11)
read(11) n1,n2,n3,nnodes_tmp
read(11) AL
nr_n=(n1*n2*n3)/nnodes_tmp
allocate(vr0(n1,n2,n3))
allocate(vr_tmp(nr_n))
do iread=1,nnodes_tmp
   read(11) vr_tmp
   if(iread.eq.1) then
   write(6,*) "read file1 ..."
   write(6,*) "vr_tmp first 9 "
   write(6,'(3(E14.7,1x))') vr_tmp(1:3)
   write(6,'(3(E14.7,1x))') vr_tmp(4:6)
   write(6,'(3(E14.7,1x))') vr_tmp(7:9)
  endif
  do ii=1,nr_n
      jj=ii+(iread-1)*nr_n
      i=(jj-1)/(n2*n3)+1
      j=(jj-1-(i-1)*n2*n3)/n3+1
      k=jj-(i-1)*n2*n3-(j-1)*n3
      vr0(i,j,k)=vr_tmp(ii)
   enddo
enddo
close(11)
deallocate(vr_tmp)
p%n1=n1
p%n2=n2
p%n3=n3
p%nnodes_tmp=nnodes_tmp
p%AL=AL
allocate(p%rho(n1,n2,n3))
p%rho=vr0
deallocate(vr0)
end subroutine read_rho

! 将2xn整数数组转换为人类可读的字符串
function array_to_string(array, n) result(str)
    integer, intent(in) :: n
    integer, dimension(2, n), intent(in) :: array
    character(len=500) :: str
    character(len=20) :: temp
    integer :: i
    
    str = ''
    
    ! 第一行：r1开头
    str = trim(str) // 'ix_'
    do i = 1, n
        write(temp, '(I0)') array(1, i)
        str = trim(str) // trim(temp)
        if (i < n) str = trim(str) // '-'
    end do
    
    ! 分隔符
    str = trim(str) // '.iy_'
    
    ! 第二行：r2开头
    do i = 1, n
        write(temp, '(I0)') array(2, i)
        str = trim(str) // trim(temp)
        if (i < n) str = trim(str) // '-'
    end do
    
end function array_to_string


! 生成完整的文件名（带前缀和扩展名）
function generate_filename(array, n, prefix, extension) result(filename)
    integer, intent(in) :: n
    integer, dimension(2, n), intent(in) :: array
    character(len=*), intent(in) :: prefix, extension
    character(len=500) :: filename
    
    filename = trim(prefix) // '.' // trim(array_to_string(array, n)) // trim(extension)
    
end function generate_filename
 
        end program plot_config_with_motif
