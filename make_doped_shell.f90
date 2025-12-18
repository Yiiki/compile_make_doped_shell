program make_doped_shell
implicit none
type config
  integer*4 :: natom
  real*8 :: AL(3,3)
  integer*4,allocatable :: tatom(:),matom(:,:)
  real*8,allocatable :: xatom(:,:)
end type config
character*256 :: fcore,fhost,foupt
integer*4 :: id_core,atom_core,id_host,atom_host
type(config) :: core, host, oupt

call read_input() ! file, fout, rato, batom_char
call read_config(fcore,core)
call read_config(fhost,host)
call check_size()
call make_dope()
call write_config(foupt,oupt)
write(6,*) ">> ",trim(foupt)
contains
subroutine check_size()
implicit none 
logical :: bad 
integer*4 :: i
do i=1,3
bad=core%AL(i,i).gt.host%AL(i,i)
if(bad) exit
end do
if(bad) then
  write(6,*) "size ERROR, dim", i, " ==> core%AL(i,i)>host%AL(i,i)"
  write(6,*) "core%AL(i,i)=",core%AL(i,i)
  write(6,*) "host%AL(i,i)=",host%AL(i,i)
  stop
end if
end subroutine check_size

subroutine make_dope()
implicit none
real*8 :: dtol=1.d-1,xtmp(3),xore(3),xost(3),rost(3)
integer*4 :: natom,iatom,i
logical :: boundary
natom=host%natom
oupt%natom=natom
oupt%AL=host%AL
allocate(oupt%tatom(natom))
allocate(oupt%xatom(3,natom))
allocate(oupt%matom(3,natom))
natom=0
xore=core%xatom(1:3,id_core)
xost=host%xatom(1:3,id_host)
rost=matmul(host%AL,xost)
do iatom=1,core%natom
xtmp=core%xatom(1:3,iatom)
xtmp=dist_min3(xtmp-xore)
xtmp=matmul(core%AL,xtmp)
do i=1,3
boundary=dabs(xtmp(i)).gt.0.5d0*core%AL(i,i)-dtol
if(boundary) exit
end do
if(.not.boundary) then
  natom=natom+1
  xtmp=xtmp+rost
  do i=1,3
  xtmp(i)=xtmp(i)/host%AL(i,i)
  end do
  oupt%xatom(1:3,natom)=xtmp
  oupt%matom(1:3,natom)=core%matom(1:3,iatom)
    if(iatom.ne.id_core) then
      oupt%tatom(natom)=core%tatom(iatom)
    else ! replace it in the host atom
      if(core%tatom(iatom).ne.atom_core) then
        write(6,*) "wrong atom_core , stop"
        stop
      end if
      oupt%tatom(natom)=atom_host
    end if
end if
end do
! go through the host config
do iatom=1,host%natom
xtmp=host%xatom(1:3,iatom)
xtmp=dist_min3(xtmp-xost)
xtmp=matmul(host%AL,xtmp)

do i=1,3
boundary=dabs(xtmp(i)).gt.0.5d0*core%AL(i,i)-dtol
if(boundary) exit
end do
if(boundary) then
natom=natom+1
oupt%xatom(1:3,natom)=host%xatom(1:3,iatom)
oupt%matom(1:3,natom)=host%matom(1:3,iatom)
oupt%tatom(natom)=host%tatom(iatom)
end if
end do
if(natom.ne.oupt%natom) then
  write(6,*) "ERROR : not fully filling, stop"
  write(6,*) "natom now",natom
  write(6,*) "oupt%natom", oupt%natom
  stop
end if 
end subroutine make_dope

subroutine check_file(file)
implicit none
character(len=*) :: file
logical :: iqst
inquire(file=trim(file),exist=iqst)
if(.not.iqst) then
  write(6,*) "ERROR missing file :", trim(file)
  stop
end if
end subroutine check_file

subroutine read_input()
implicit none
integer*4 :: new_unit
call check_file("make_doped_shell.input")
open(newunit=new_unit,file="make_doped_shell.input")
rewind(new_unit)
read(new_unit,*) fcore
read(new_unit,*) id_core, atom_core
read(new_unit,*) fhost
read(new_unit,*) id_host, atom_host
read(new_unit,*) foupt
close(new_unit)
write(6,*) "core config", trim(fcore)
write(6,*) "dopant id and type", id_core, atom_core
write(6,*) "host config", trim(fhost)
write(6,*) "dopant id and type", id_host, atom_host
write(6,*) "oupt config", trim(foupt)
end subroutine read_input

function dist_func(cfg,iatom,jatom) result(y)
implicit none
type(config) :: cfg
integer*4 :: iatom,jatom
real*8 :: y(3)
y=cfg%xatom(1:3,iatom)-cfg%xatom(1:3,jatom)
y=matmul(cfg%AL,y)
end function dist_func


function dist_min3(x) result(y)
implicit none
real*8,intent(in) :: x(3)
real*8 :: y(3)
y=mod(mod(x,1.d0)+1.5d0,1.d0)-0.5d0
end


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

subroutine read_config(file,cfg)
implicit none
integer*4 :: new_unit,iatom
character(len=*) :: file
type(config) :: cfg
call check_file(file)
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

end program make_doped_shell
