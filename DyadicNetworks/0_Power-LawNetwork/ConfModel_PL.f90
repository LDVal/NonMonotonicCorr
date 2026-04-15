! Main Program
!
! This program simulates a node percolation process
! on correlated networks.


! Input files:
! NamePk : file containing the degree distribution.
!          Format: k   P(k)
!
! Nameff : file containing the joint excess-degree distribution
!          P1(k~, k~'), where k~ and k~' are excess degrees of
!          nodes connected by an edge.
!          Format: k~   k~'   P1(k~,k~')
!

! Input parameters:
! N_node : number of nodes
! k_min  : minimum degree
! k_max  : maximum degree
! nrea   : number of realizations
! p_0    : initial fraction of non-removed nodes
! salto  : step size in p
! nptos  : number of p values explored


!Output files
! 1) Fraction of nodes in the giant component (Pinf) vs p
! 2) Average size of the second largest cluster (S2) vs p

module globals
  implicit none
    
  integer k_min,k_max
  integer N_node    
  integer nptos
  integer suma
  
  integer cluster_number,max_mass,ss2,gc 
   
  real(8) r

  integer,allocatable,dimension(:)::edge
  integer,allocatable,dimension(:)::node
  integer,allocatable,dimension(:)::kk
  integer,allocatable,dimension(:)::cluster,mass
  integer,allocatable,dimension(:)::State
    
  real(8),allocatable,dimension(:)::fraction1
  real(8),allocatable,dimension(:)::Pinf,S2

  real(8),allocatable,dimension(:)::Pk
  
  real(8),allocatable,dimension(:,:)::PPE

end module globals

module random
  save
  integer::q1=1,q2=104
  integer ir(670)
  real(8)::nmax=2*(2**30-1)+1
  real(8) sig
  integer::sem(670)
end module random



Program Perc
  use globals
  use random

  implicit none
  integer i,k,rea,nrea
  integer k0,k1,k2
  integer cont 
  
  real(8) AuxR
  real(8) corr_media
  real(8) salto,p_0
  real(8) corr,param
 

  character(5) Var1
  character(7) Var2 
  character(8) Var3
  character(14) NamePk,Nameff
  
  ! Input files
  NamePk    ='Pk0-0.9900.dat'
  Nameff    ='ff-0.9900.dat'
  param     =-0.9900
  
  ! Simulation parameters
  N_node =1000000
  nrea   =100

  k_min  =2
  k_max  =50

  p_0    =0d0
  salto  =0.001d0
  nptos  =1000

  allocate(kk(N_node),node(N_node),fraction1(nptos))
  allocate(cluster(N_node),mass(N_node))
  allocate(State(N_node))
  allocate(Pinf(nptos),S2(nptos))
  allocate(Pk(0:k_max))
  allocate(PPE(0:k_max-1,0:k_max-1))
  
  ! ---------------------------
  ! Read degree distribution P(k)
  ! ---------------------------
  Pk=0d0  
  open(1,file=NamePk)
  cont=0
  do 
     read(1,*,end=33)
     cont=cont+1
  enddo
  
33 rewind(1) 
  do i=1,cont
     read(1,*) k0,AuxR
     Pk(k0)   =AuxR
  enddo
  close(1)

  Pk=Pk/sum(Pk)
  
  ! ---------------------------
  ! Read joint excess degree distribution P1
  ! ---------------------------  
  open(1,file=Nameff)
  cont=0
  do 
     read(1,*,end=34)
     cont=cont+1
  enddo

34 rewind(1)
  PPE       =0d0
  do i=1,cont
     read(1,*)k0,k1,AuxR
     PPE(k0,k1) =AuxR
  enddo
  PPE       =PPE/sum(PPE)
  close(1)

  call initialize_random
  
  ! Generate p values
  do i=nptos,1,-1
     fraction1(i)=(p_0+salto*i)
  enddo


  Pinf      =0
  S2        =0d0  
  corr_media=0

  write(Var3,'(I8)') N_node
  call zeros(Var3)
  write(Var2,'(F7.4)') param
  call zeros(Var2)

  do rea=1,nrea
     print*,rea
     open(1,file='rea_Nodes_'//Var3//'_'//Var2//'.dat')
     write(1,*)rea
     close(1)
     print*, "Generating network with correlations"
     call ConfModel
     call correlacion(corr)  
     print*,'final Pearson correlation coefficient:',corr
     corr_media=corr_media+corr
     print*, "Starting Percolation Process"
     call bombingRandom

     deallocate(edge)

     jj:if(mod(rea,1)==0)then

     
        open(1,file='Pinf_Nodes_'//Var3//'_'//Var2//'.dat')
        write(1,*)"##",rea,corr_media/dble(rea)
        do i=1,nptos
           write(1,*)1d0-fraction1(i),Pinf(i)/real(rea)
        enddo
        close(1)

        open(1,file='S2_Nodes_'//Var3//'_'//Var2//'.dat')
        write(1,*)"##",rea,corr_media/dble(rea)
        do i=1,nptos
           write(1,*)1d0-fraction1(i),S2(i)/dble(rea)
        enddo
        close(1)
     endif jj

  enddo

end Program Perc



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!   Configuration Model with Correlation
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine ConfModel
  use globals
  use random
  implicit none
  integer i,j,k
  integer vec
  integer nod1,nod2,mayor,menor
  integer cuento,Nstubs
  integer link,stub1,stub2
  integer Aux,flag
  integer kknod,kkneigh
  integer PairSelect  
  integer sumaMax
  
  real(8) ws
    
  integer, allocatable, dimension(:)::kkAux  
  integer, allocatable, dimension(:)::NstubsMulti,NstubsMultiAux
  integer, allocatable, dimension(:,:)::listastubsMulti
  
  real(8), dimension(0:k_max)::weight
  
  real(8), dimension(-1:(k_max-k_min+1)*(k_max-k_min+1))::MegaPPEAcum
  integer, dimension(-1:(k_max-k_min+1)*(k_max-k_min+1),2)::CoordMegaAcum

  allocate(NstubsMulti(k_min:k_max),NstubsMultiAux(k_min:k_max))
  allocate(kkAux(n_node))

2 ws   =0
  MegaPPEAcum=0d0
  CoordMegaAcum=0
  Aux  =0

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build cumulative distribution of P1(k~,k~')
  ! (flattened into a 1D array for sampling)
  do i=k_min-1,k_max-1
     do j=k_min-1,k_max-1
        Aux   =Aux+1
        ws    =ws+PPE(i,j)
        MegaPPEAcum(Aux)=ws
        CoordMegaAcum(Aux,1)=i
        CoordMegaAcum(Aux,2)=j
     enddo
  enddo


  kk=0

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build cumulative distribution of P(k)
  weight=0
  ws=0
  do i=0,k_max
     ws=ws+Pk(i)
     weight(i)=ws
  enddo

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Assign degree to each node
  kk=0 
  do i=1,N_node
     call rand
     do j=1,k_max
        if(weight(j-1)<=r.and.r<=weight(j)) then
           kk(i)=j
           exit
        endif
     enddo
  enddo

  ! Ensure total number of stubs is even
  suma=sum(kk)
  if(mod(suma,2).ne.0) go to 2
  
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Count number of stubs per degree class
  NstubsMulti    =0
  NstubsMultiAux      =0
  do i=1,N_node
     NstubsMulti(kk(i))=NstubsMulti(kk(i))+kk(i)
  enddo
  
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build stub lists grouped by node degree
  ! Each stub is associated with a node index
  sumaMax  =maxval(NstubsMulti)
  
  allocate(listastubsMulti(k_min:k_max,sumaMax))  
  listastubsMulti =0  
  do i=1,N_node
     Aux  =kk(i)
     if(Aux==0) cycle
     do k=1,Aux
        NstubsMultiAux(Aux)=NstubsMultiAux(Aux)+1
        listastubsMulti(Aux,NstubsMultiAux(Aux))=i
     enddo     
  enddo

  allocate(edge(suma))
  edge=0

  node(1)=1
  do i=1,n_node-1
     node(i+1)=node(i)+kk(i)
  enddo

  edge            =0
  kkAux           =0
  cuento          =0
  flag            =0
  Nstubs          =sum(NstubsMulti)  
   
  
  !connecting stubs
  do while(Nstubs>0)
3    if(cuento==1000000.or.flag==1) then
        if(Nstubs/dble(sum(kk))<0.0001d0)goto 31
        !Si Nstubs/dble(sum(kk))>0.0001d0
        print*, "Network generation failed :(   ","Unmatched stub fraction:",Nstubs/dble(sum(kk))
        print*,"trying again"
	deallocate(listastubsMulti,edge)
	go to 2
     end if
     
     !we generate a random pair of connectivities (~k,~k') from P1(~k,~k')
     call rand
     do j=0,(k_max-k_min+1)*(k_max-k_min+1)
        if(MegaPPEAcum(j-1)<=r.and.r<MegaPPEAcum(j)) then
           PairSelect=j
           exit
        endif
     enddo     
     
     ! Convert excess degree to node degree     
     kknod     =CoordMegaAcum(PairSelect,1)+1  !connectivity of the first node
     kkneigh   =CoordMegaAcum(PairSelect,2)+1  !connectivity of the second node
     
     
     ! If no stubs left for those degrees: update distribution
     if(NstubsMulti(kknod)==0.or.NstubsMulti(kkneigh)==0)then
        call updateMegaPPEAcum(MegaPPEAcum,NstubsMulti,CoordMegaAcum,flag) 
        goto 3           
     endif
     
     ! Select random stubs from each degree class
     call rand
     stub1=r*NstubsMulti(kknod)+1
     nod1 =listastubsMulti(kknod,stub1)

     call rand
     stub2=r*NstubsMulti(kkneigh)+1
     nod2=listastubsMulti(kkneigh,stub2)    

     ! Avoid self-loops   
     if(nod1.ne.nod2) then
        ! Avoid multiple connections
	do k=1,kkAux(nod1)
           if(edge(node(nod1)+k-1)==nod2)then
              cuento=cuento+1
              go to 3
           endif
	enddo
	
	! Create edge (undirected)
	edge(node(nod1)+kkAux(nod1))=nod2
	edge(node(nod2)+kkAux(nod2))=nod1

	kkAux(nod1)=kkAux(nod1)+1
	kkAux(nod2)=kkAux(nod2)+1

        ! Remove used stubs
        if(kknod==kkneigh)then
           ! Case: both stubs belong to nodes with the same degree
	   mayor=max0(stub1,stub2)
	   menor=min0(stub1,stub2)
	   Aux  =NstubsMulti(kknod)
	   if(mayor==Aux) then
	      listastubsMulti(kknod,mayor)  =listastubsMulti(kknod,Aux)
	      listastubsMulti(kknod,menor)  =listastubsMulti(kknod,Aux-1)
	   else 
              if (mayor==Aux-1) then
                 listastubsMulti(kknod,menor)  =listastubsMulti(kknod,Aux)
              else
	         listastubsMulti(kknod,mayor)  =listastubsMulti(kknod,Aux)
	         listastubsMulti(kknod,menor)  =listastubsMulti(kknod,Aux-1)                 
              endif
	   endif
	   Nstubs=Nstubs-2
	   NstubsMulti(kknod) =NstubsMulti(kknod)-2
	else
	   ! Case: stubs belong to nodes with different degrees
	   Aux                           =NstubsMulti(kknod)
	   listastubsMulti(kknod,stub1)  =listastubsMulti(kknod,Aux)
	   NstubsMulti(kknod)            =NstubsMulti(kknod)-1
	   
	   Aux                             =NstubsMulti(kkneigh)
	   listastubsMulti(kkneigh,stub2)  =listastubsMulti(kkneigh,Aux)
	   NstubsMulti(kkneigh)            =NstubsMulti(kkneigh)-1	   
	   
	   Nstubs=Nstubs-2
	endif
	
	cuento =0

     else
        cuento=cuento+1
        go to 3
     endif
  enddo
  
31  kk  =kkAux
    print*,"Yes!! Network successfully generated!   ","Unmatched stub fraction:",Nstubs/dble(sum(kk))
    print*,"..................................."
    deallocate(kkAux)

end subroutine ConfModel

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine updateMegaPPEAcum(MegaPPEAcum,NstubsMulti,CoordMegaAcum,flag) 
! This subroutine recomputes the cumulative joint distribution P1 when some degree classes are depleted (no remaining stubs).
! It restricts the distribution to degree pairs that still have available stubs.
! If no valid connections remain (i.e., total probability = 0), then flag = 1 and the edge construction process stops.

  use Globals
  implicit none

  integer i,j
  integer Aux
  integer flag
  
  real(8) ws
  
  integer,dimension(k_min:k_max)::NstubsMulti
  integer, dimension(-1:(k_max-k_min+1)*(k_max-k_min+1),2)::CoordMegaAcum
  
  real(8),allocatable,dimension(:,:)::PPENew
  real(8), dimension(-1:(k_max-k_min+1)*(k_max-k_min+1))::MegaPPEAcum
  
  
  allocate(PPENew(0:k_max-1,0:k_max-1))
  PPENew       =0d0
  MegaPPEAcum  =0d0
  CoordMegaAcum=0
  Aux          =0
  ws           =0
  
  do i=k_min-1,k_max-1
  
     if(NstubsMulti(i+1)==0)cycle
     do j=k_min-1,k_max-1   
        if(NstubsMulti(j+1)==0)cycle 
        PPENew(i,j)=PPE(i,j)  
     enddo
  enddo
  
  if(sum(PPENew)==0d0)then
     !si el numero de 
     flag  =1
     return
  endif

  
  PPENew  =PPENew/dble(sum(PPENew))
  
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!Cumulative distribution \sum_{~k}\sum_{~k'}P1(~k,~k')
  do i=k_min-1,k_max-1
     do j=k_min-1,k_max-1
        Aux   =Aux+1
        ws    =ws+PPENew(i,j)
        MegaPPEAcum(Aux)=ws
        CoordMegaAcum(Aux,1)=i
        CoordMegaAcum(Aux,2)=j
     enddo
  enddo
  


end subroutine
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!Cluster identification
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine cluster_id
use Globals
implicit none

integer M,i,j,k
integer nburn,cs

integer,dimension(N_node)::ocupp
integer,dimension(0:N_node+1)::w


ss2=0
ocupp=1
cluster=0
cluster_number=0
mass=0
max_mass=0
do i=1,N_node
   if(State(i)==0) cycle
   if(cluster(i) .eq. 0.and.ocupp(i)==1) then 
      cluster_number=cluster_number+1
      w(0)=i
      nburn=1
      cs=0
      do while(nburn.ne.0)
         nburn=nburn-1
         j=w(nburn)
         cluster(j)=cluster_number
         cs=cs+1
         do k=0,kk(j)-1
            m=edge(node(j)+k)
            if(cluster(m) == 0.and.ocupp(m)==1.and.State(m)==1) then
               ocupp(m)=0  
               w(nburn)=m
               nburn=nburn+1
            endif
         enddo
      enddo
      mass(cluster_number)=cs
      if(cs > max_mass) then
         max_mass=cs
         gc=cluster_number
      endif
      if(cs > ss2.and.cs < max_mass) ss2=cs
    endif
enddo
end subroutine cluster_id


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!   Correlacion de red Total
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine correlacion(corr)
  use globals
  
  implicit none
  integer i,j
  
  real(8) M
  real(8) produc_kj,sum_jk2,sum_jk3
  real(8) corr


  M=sum(dble(kk))
  produc_kj=0
  sum_jk2=0
  sum_jk3=0  

  
  do i=1,N_node
     do j=0,kk(i)-1
         produc_kj=produc_kj+kk(i)*kk(edge(node(i)+j))
     enddo
  enddo

  sum_jk2=sum((dble(kk))**2)
  sum_jk3=sum((dble(kk))**3)


  corr=(dble(produc_kj)/dble(M)-sum_jk2**2/real(M)**2)/(sum_jk3/dble(M)-sum_jk2**2/dble(M)**2)

end subroutine correlacion




!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!      Bombing
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

Subroutine bombingRandom

  use globals
  use random

  implicit none
  integer i,nn
  integer sel1,sel2
  integer ptos
  
  real(8) T
  
  integer, allocatable, dimension(:)::ListNod

  State     =1

  allocate(ListNod(N_node))
  do i=1,N_node
     ListNod(i)   =i
  enddo


  nn=N_node
  do ptos=1,nptos
     T=1d0-fraction1(ptos)
     kill:do while(nn/dble(N_node)>T)
        call rand
        sel1  =r*nn+1
        sel2  =ListNod(sel1)
        State(sel2)    =0
        ListNod(sel1)  =ListNod(nn)
        nn=nn-1
     enddo kill
     
     call cluster_id
     Pinf(ptos) =Pinf(ptos)+max_mass/dble(N_node)
     S2(ptos)   =S2(ptos)+ss2
  enddo


end subroutine bombingRandom


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!   Seed for the Pseudorandom number generator
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine initialize_random
  use globals
  use random
  implicit none

  integer i,see(33)
  integer hour

  CALL SYSTEM_CLOCK(hour)
  !hour=522428010
  print*,'seed',hour  
  
  see=hour
  CALL RANDOM_SEED(put=see)		
  CALL RANDOM_SEED(get=see)

  do i=1,670
     call random_number(r)
     sem(i)   =r*nmax
     ir(i)    =i+1
  enddo
  ir(670)=1
  return
end subroutine initialize_random
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!   Pseudo-random number generator
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine rand
  use globals
  use random
  implicit none

 1 q1=ir(q1)
  q2=ir(q2)
  sem(q1)= IEOR(sem(q1),sem(q2))
  r=dfloat(sem(q1))/nmax
  if(r==1d0.or.r==0d0) go to 1
  return
end subroutine rand


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!   Zero Character
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine zeros(b)
 implicit none
 
 character(*):: b
 integer i
 
 do i=1,len(b)
   if (b(i:i)==' ') then  
      b(i:i)='0'
   endif
 end do
end subroutine zeros
