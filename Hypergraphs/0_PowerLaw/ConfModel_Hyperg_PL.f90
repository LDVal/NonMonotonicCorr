! Main Program
! This program simulates a node percolation process on correlated
! hypergraphs using a bipartite representation.
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Input files:
! NamePk : hyperdegree distribution P(k) for nodes
!          Format: k   P(k)
!
! NameQk : cardinality distribution Q(m) for hyperedges/factor nodes
!          Format: m   Q(m)
!
! Nameff : joint excess distribution P1(k~, m~)
!          where k~ is excess hyperdegree of nodes, and m~ is excess cardinality of hyperedges
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Input parameters:
! N_nodeI : number of nodes
! nrea    : number of realizations
! k_min   : minimum hyperdegree
! k_max   : maximum hyperdegree
! M_min   : minimum hyperedge size/cardinality
! M_max   : maximum hyperedge size/cardinality
!
! p_0     : initial fraction of removed nodes
! salto   : step size in p
! nptos   : number of p values explored
!
! ---------------------------
! Output:
! ---------------------------
! Pinf : relative size of the giant component (normalized by N_nodeI) vs p
! S2   : size of the second largest component vs p


module globals
  implicit none
    
  integer M_min,M_max,k_min,k_max
  integer N_node,N_nodeC,N_nodeI
    
  integer nptos
  integer gc
  integer suma
  integer cluster_number,max_mass,max_massI,ss2
  real(8) Mmed,kmedI
  real(8) r

  integer,allocatable,dimension(:)::edge
  integer,allocatable,dimension(:)::node
  integer,allocatable,dimension(:)::kk
  integer,allocatable,dimension(:)::cluster,mass
  integer,allocatable,dimension(:)::State,StateGlob
    
  real(8),allocatable,dimension(:)::fraction1
  real(8),allocatable,dimension(:)::Pinf,S2
  
  real(8),allocatable,dimension(:)::Qm,PkI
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
  character(14) NamePk,NameQk,Nameff

  ! Input files
  NamePk    ='Pk0-0.4000.dat'
  NameQk    ='Qk0-0.4000.dat'
  Nameff    ='ff-0.4000.dat'
  param     =-0.4000

  ! Simulation parameters
  N_nodeI=1000000
  nrea=250

  k_min  =2
  k_max  =20

  M_min  =2!0
  M_max  =20!10
  

  p_0=0d0
  salto=0.001d0
  nptos=1000
 
  allocate(Qm(0:M_max),PkI(0:k_max))
  allocate(Pinf(nptos),S2(nptos))
  allocate(fraction1(nptos))  
  allocate(PPE(0:k_max-1,0:M_max-1))
  
  
  do i=nptos,1,-1
     fraction1(i)=p_0+salto*i
  enddo

  Qm=0d0
  PkI=0d0
  ! Read P(k) (node hyperdegree distribution)  
  open(1,file=NamePk)
  cont=0
  do 
     read(1,*,end=33)
     cont=cont+1
  enddo
  
33 rewind(1) 
  do i=1,cont
     read(1,*) k0,AuxR
     PkI(k0)   =AuxR
  enddo
  close(1)
  
  ! Read Q(m) (hyperedge cardinality distribution)  
  open(1,file=NameQk)
  cont=0
  do 
     read(1,*,end=44)
     cont=cont+1
  enddo
  
44 rewind(1) 
  do i=1,cont
     read(1,*) k0,AuxR
     Qm(k0)   =AuxR
  enddo
  close(1)  

  Qm=Qm/sum(Qm)
  PkI=PkI/sum(PkI)

  ! Compute average hyperdegree and cardinality
  kmedI=0d0
  do i=k_min,k_max
     kmedI=kmedI+i*PkI(i)
  enddo

  Mmed=0d0
  do i=M_min,M_max
     Mmed=Mmed+i*Qm(i)
  enddo

  ! Determine number of factor nodes
  N_nodeC=kmedI*(N_nodeI/Mmed)
  N_node=N_nodeC+N_nodeI


  ! Read joint distribution P1(k~,m~)  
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



  allocate(kk(N_node),node(N_node))
  allocate(cluster(N_node),mass(N_node))
  allocate(State(N_node))
  allocate(StateGlob(N_node))
  

  call initialize_random

  Pinf      =0
  S2        =0d0
  corr_media=0

  write(Var3,'(I8)') N_nodeI
  call zeros(Var3)
  write(Var2,'(F7.4)') param
  call zeros(Var2)
  
  do rea=1,nrea
     print*,rea
     open(1,file='rea_NodeI_'//Var3//'_'//Var2//'.dat')
     write(1,*)rea
     close(1)        
     print*,"Generating correlated hypergraph"
     call ConfModelHypergraph
     call correlationBipartite(corr)
     print*,'final Pearson correlation coefficient:',corr
     corr_media=corr_media+corr
     print*,"Starting percolation process"
     call bombingRandom

     deallocate(edge)

     jj:if(mod(rea,1)==0)then
     
        open(1,file='Pinf_N_nodeI_'//Var3//'_'//Var2//'.dat')
        write(1,*)"##",rea,corr_media/dble(rea),N_node
        do i=1,nptos
           write(1,*)1d0-fraction1(i),Pinf(i)/real(rea)/N_nodeI
        enddo
        close(1)

        open(1,file='S2_N_nodeI_'//Var3//'_'//Var2//'.dat')
        write(1,*)"##",rea,corr_media/dble(rea),N_node
        do i=1,nptos
           write(1,*)1d0-fraction1(i),S2(i)/dble(rea)
        enddo
        close(1)
     endif jj     

  enddo
  print*,"Average correlation:",corr_media/nrea

end Program Perc





!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!
!!!   Configuration Model for Hypergraphs with Correlation
!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine ConfModelHypergraph
  use globals
  use random
  implicit none
  integer i,j,k
  integer vec
  integer nod1,factnod1,mayor,menor
  integer cuento
  integer mlinksI,mlinksC
  integer link,stub1,stub2
  integer Aux
  integer kknod,kkfact
  integer flag
  integer PairSelect
  integer counting, nstubs,nstubsNod,nstubsFac,nstubGlob
  integer sumaMaxC,sumaMaxI
  real(8) ws
    
  integer, allocatable, dimension(:)::kkAux
  
  integer, allocatable, dimension(:)::NstubsMultiN,NstubsMultiF,NstubsMultiAuxN,NstubsMultiAuxF
  integer, allocatable, dimension(:,:)::listastubsMultiN,listastubsMultiF
  
  real(8), dimension(0:k_max)::weightP
  real(8), dimension(0:M_max)::weightQ
  
  real(8), dimension(-1:(k_max-k_min+1)*(M_max-M_min+1))::MegaPPEAcum
  integer, dimension(-1:(k_max-k_min+1)*(M_max-M_min+1),2)::CoordMegaAcum


  allocate(NstubsMultiN(k_min:k_max),NstubsMultiF(M_min:M_max),NstubsMultiAuxN(k_min:k_max),NstubsMultiAuxF(M_min:M_max))
  allocate(kkAux(n_node))

2 ws   =0
  MegaPPEAcum  =0d0
  CoordMegaAcum=0
  Aux  =0
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build cumulative joint distribution P1(k~,m~)
  do i=k_min-1,k_max-1
     do j=M_min-1,M_max-1
        Aux   =Aux+1
        ws    =ws+PPE(i,j)
        MegaPPEAcum(Aux)=ws
        CoordMegaAcum(Aux,1)=i
        CoordMegaAcum(Aux,2)=j
     enddo
  enddo

  kk=0

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build cumulative P(k) (node hyperdegree)
  weightP=0
  ws=0
  do i=0,k_max
     ws=ws+PkI(i)
     weightP(i)=ws
  enddo

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build cumulative Q(m) (hyperedge cardinality)
  weightQ=0
  ws=0
  do i=0,M_max
     ws=ws+Qm(i)
     weightQ(i)=ws
  enddo


  kk=0 
  Aux  =0


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Assign hyperdegrees to nodes
  do i=1,N_nodeI
     call rand
     do j=1,k_max
        if(weightP(j-1)<=r.and.r<=weightP(j)) then
           kk(i)=j
           exit
        endif
     enddo
  enddo

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Assign cardinalities to factor nodes
  do i=N_nodeI+1,N_node
     call rand
     do j=1,M_max
        if(weightQ(j-1)<=r.and.r<=weightQ(j)) then
           kk(i)=j
           exit
        endif
     enddo
  enddo

  ! Total number of stubs (must match on both sides)
  nstubsNod =sum(kk(1:N_nodeI))
  nstubsFac =sum(kk(N_nodeI+1:N_node))
  nstubs    =nstubsNod+nstubsFac
  nstubGlob =nstubs
  
  ! If mismatch is too large : restart
  if(abs(nstubsNod-nstubsFac)>0.01d0*(kmedI*N_nodeI)) goto 2


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Count stubs per hyperdegree (nodes)
  NstubsMultiN   =0
  NstubsMultiAuxN     =0
  do i=1,N_nodeI
     NstubsMultiN(kk(i))=NstubsMultiN(kk(i))+kk(i)
  enddo  
  sumaMaxI  =maxval(NstubsMultiN)  
  allocate(listastubsMultiN(k_min:k_max,sumaMaxI))

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Count stubs per cardinality (factor nodes)
  NstubsMultiF   =0
  NstubsMultiAuxF     =0
  do i=N_nodeI+1,N_node
     NstubsMultiF(kk(i))=NstubsMultiF(kk(i))+kk(i)
  enddo
  sumaMaxC  =maxval(NstubsMultiF)
  allocate(listastubsMultiF(M_min:M_max,sumaMaxC))
  
  listastubsMultiN =0
  listastubsMultiF =0

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build stub lists (nodes) 
  do i=1,N_nodeI
     Aux  =kk(i)
     if(Aux==0) cycle
     do k=1,Aux
        NstubsMultiAuxN(Aux)=NstubsMultiAuxN(Aux)+1
        listastubsMultiN(Aux,NstubsMultiAuxN(Aux))=i
     enddo     
  enddo

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Build stub lists (factor nodes)  
  do i=N_nodeI+1,N_node
     Aux  =kk(i)
     if(Aux==0) cycle
     do k=1,Aux
        NstubsMultiAuxF(Aux)=NstubsMultiAuxF(Aux)+1
        listastubsMultiF(Aux,NstubsMultiAuxF(Aux))=i
     enddo     
  enddo  
  
  suma  =sum(kk)
  allocate(edge(suma))
  edge=0

  node(1)=1
  do i=1,n_node-1
     node(i+1)=node(i)+kk(i)
  enddo

  edge        =0
  kkAux       =0
  cuento      =0
  mlinksI          =sum(NstubsMultiN)
  mlinksC          =sum(NstubsMultiF)
  flag             =0
  
  do while(mlinksI>0.and.mlinksC>0)
3    if(cuento==1000000.or.flag==1) then
        if((mlinksI+mlinksC)/dble(sum(kk))<0.01d0)goto 31
        print*,"Hypergraph generation failed :(   ","Unmatched stub fraction:",(mlinksI+mlinksC)/dble(sum(kk))
        print*,"trying again"
	deallocate(listastubsMultiN,listastubsMultiF,edge)
	go to 2
     end if  
     
     ! Sample (k~,m~) from joint distribution
     call rand         
     do j=0,(k_max-k_min+1)*(M_max-M_min+1)
        if(MegaPPEAcum(j-1)<=r.and.r<MegaPPEAcum(j)) then
           PairSelect=j
           exit
        endif
     enddo
     kknod   =CoordMegaAcum(PairSelect,1)+1  !hyperdegree of the node
     kkfact  =CoordMegaAcum(PairSelect,2)+1  !cardinality of factor node
  
     ! If no stubs remain for the selected hyperdegree (kknod) or
     ! cardinality (kkfact), recompute the joint distribution P1(k~,m~)
     ! restricted to the remaining (non-depleted) classes
     if(NstubsMultiN(kknod)==0.or.NstubsMultiF(kkfact)==0)then
        call updateMegaPPEAcum(MegaPPEAcum,NstubsMultiN,NstubsMultiF,CoordMegaAcum,flag) 
        goto 3           
     endif

     ! Select stubs
     call rand
     stub1=r*NstubsMultiN(kknod)+1
     nod1 =listastubsMultiN(kknod,stub1)
     
     call rand
     stub2=r*NstubsMultiF(kkfact)+1
     factnod1=listastubsMultiF(kkfact,stub2)    

     ! Avoid multiple connections
     do k=1,kkAux(nod1)
        if(edge(node(nod1)+k-1)==factnod1)then
           cuento=cuento+1
           go to 3
        endif
     enddo
     
     ! Create bipartite link
     edge(node(nod1)+kkAux(nod1))=factnod1
     edge(node(factnod1)+kkAux(factnod1))=nod1
     
     kkAux(nod1)    =kkAux(nod1)+1
     kkAux(factnod1)=kkAux(factnod1)+1

     ! Remove used stubs 
     Aux                            =NstubsMultiN(kknod)
     listastubsMultiN(kknod,stub1)  =listastubsMultiN(kknod,Aux)
     NstubsMultiN(kknod)            =NstubsMultiN(kknod)-1
     
     Aux                            =NstubsMultiF(kkfact)
     listastubsMultiF(kkfact,stub2) =listastubsMultiF(kkfact,Aux)
     NstubsMultiF(kkfact)           =NstubsMultiF(kkfact)-1	   
     
     mlinksI=mlinksI-1
     mlinksC=mlinksC-1
     
     cuento=0

  enddo
  
31 kk  =kkAux
   print*,"Yes!! Hypergraph successfully generated!   ","Unmatched stub fraction:",(mlinksI+mlinksC)/dble(sum(kk))
   print*,"..................................."
   deallocate(kkAux)

end subroutine ConfModelHypergraph


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine updateMegaPPEAcum(MegaPPEAcum,NstubsMultiN,NstubsMultiF,CoordMegaAcum,flag) 
  !Esta subrutina recalcula la distribucion acumulada cuando los nodos de hypergrado k o los factor nodes de cardinalidad m se agotaron
  !Si todos los stubs remanentes tienen probabilidad nula de conectarse entre ellos (de acuerdo a PPE(i,j)) 
  !entonces flag=1, y se detiene la formación de enlaces

  use Globals
  implicit none

  integer i,j
  integer Aux
  integer flag
  
  real(8) ws
  
  integer,dimension(k_min:k_max)::NstubsMultiN
  integer,dimension(M_min:M_max)::NstubsMultiF
  integer, dimension(-1:(k_max-k_min+1)*(M_max-M_min+1),2)::CoordMegaAcum
  
  real(8),allocatable,dimension(:,:)::PPENew
  real(8), dimension(-1:(k_max-k_min+1)*(M_max-M_min+1))::MegaPPEAcum
  
  
  allocate(PPENew(0:k_max-1,0:M_max-1))
  PPENew       =0d0
  MegaPPEAcum  =0d0
  CoordMegaAcum=0
  Aux          =0
  ws           =0
  
  do i=k_min-1,k_max-1
  
     if(NstubsMultiN(i+1)==0)cycle
     do j=M_min-1,M_max-1   
        if(NstubsMultiF(j+1)==0)cycle 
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
  !!Cumulative distribution \sum_{~k}\sum_{~m}P1(~k,~m)
  do i=k_min-1,k_max-1
     do j=M_min-1,M_max-1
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
integer nburn,cs,csi

integer,dimension(N_node)::ocupp
integer,dimension(0:N_node+1)::w


ss2=0
ocupp=1
cluster=0
cluster_number=0
mass=0
max_mass=0
max_massI=0
do i=1,N_nodeI
   if(StateGlob(i)==0) cycle
   if(cluster(i) .eq. 0.and.ocupp(i)==1) then 
      cluster_number=cluster_number+1
      w(0)=i
      nburn=1
      cs=0
      csi=0
      do while(nburn.ne.0)
         nburn=nburn-1
         j=w(nburn)
         cluster(j)=cluster_number
         cs=cs+1
         if(j<N_nodeI)csi=csi+1
         do k=0,kk(j)-1
            m=edge(node(j)+k)
            if(cluster(m) == 0.and.ocupp(m)==1.and.StateGlob(m)==1) then
               ocupp(m)=0  
               w(nburn)=m
               nburn=nburn+1
            endif
         enddo
      enddo
      if(max_massI<csi)then
         max_massI=csi
      endif
      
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

subroutine correlationBipartite(corr)
  use globals
  
  implicit none
  integer i,j
  real(16) produc_kj,MmedC,MmedC2,kmedII,kmedII2,contt
  real(8) corr


  produc_kj=0d0
  MmedC   =0d0
  kmedII   =0d0
  MmedC2  =0d0
  kmedII2  =0d0
  
  contt=0d0
  do i=1,N_nodeI     
     do j=0,kk(i)-1

         produc_kj=produc_kj+(kk(i)-1)*(kk(edge(node(i)+j))-1)
         MmedC  =MmedC+(kk(i)-1)
         MmedC2 =MmedC2+(kk(i)-1)**2d0
         kmedII  =kmedII+(kk(edge(node(i)+j))-1)
         kmedII2 =kmedII2+(kk(edge(node(i)+j))-1)**2d0
         contt=contt+1d0
     enddo
  enddo
  produc_kj=produc_kj/contt
  MmedC   =MmedC/contt
  MmedC2  =MmedC2/contt
  kmedII   =kmedII/contt
  kmedII2  =kmedII2/contt
  
  corr=(produc_kj-kmedII*MmedC)/((MmedC2-MmedC**2d0)*(kmedII2-kmedII**2d0))**0.5d0

end subroutine correlationBipartite
  
  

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
  integer i,j,k
  integer ptos
  integer flag,nod
  
  real(8) pp  


  State     =1

  do i=1,nptos
     StateGlob   =1
     pp          =fraction1(i)
     do j=1,N_nodeI
        call rand
        if(r<pp)then
           StateGlob(j)=0
        endif
     enddo
     do j=N_nodeI+1,N_node
        flag  =0
        do k=1,kk(j)
           nod  =edge(node(j)+k-1)
           if(StateGlob(nod)==0)then
              flag  =1
              exit
           endif
        enddo
        if(flag==1)StateGlob(j)=0           
     enddo
     call cluster_id
     Pinf(i)=Pinf(i)+max_massI 
     S2(i)   =S2(i)+ss2       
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

