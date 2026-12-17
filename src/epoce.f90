
!--------------------------------------------------------------------
!                   Function CVPL for Joint frailty model
!--------------------------------------------------------------------


    subroutine cvpl(nobs,nsujet,groupe0,c0,cdc0,nva10,nva20,ve0,vedc0, &
    typeof0,nz0,zi0,ttt0,tttdc0,nbintervR0,nbintervDC0,np,b,H_1, &
    t00,t10,t0dc0,t1dc0,nt,valT,rl_cond,epoir,contribt,atrisk,biv_surv0,indic_alpha0,cvpol0) !> ajout biv_surv 12/2026 Hélène

    use comon,only:typeof,nst,nbintervR,nbintervDC,nva,nva1,nva2,ve,vedc, &
    effet,nz1,nz2,zi,ttt,tttdc,c,cdc,date,ndate,datedc,ndatedc,t0,t1,t0dc,t1dc,g
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !> ajout 12/2026 Hélène
    
    implicit none

    integer,intent(in)::np,nobs,nsujet,nt,nva10,nva20,typeof0,nz0,nbintervR0,nbintervDC0
    integer,dimension(nobs),intent(in)::c0,groupe0
    integer,dimension(nsujet),intent(in)::cdc0
    double precision,dimension(nobs,nva10),intent(in)::ve0
    double precision,dimension(nsujet,nva20),intent(in)::vedc0
    double precision,dimension(-2:nz0+3),intent(in)::zi0
    double precision,dimension(0:nbintervR0),intent(in)::ttt0
    double precision,dimension(0:nbintervDC0),intent(in)::tttdc0
    double precision,dimension(np),intent(in)::b
    double precision,dimension(np,np),intent(in)::H_1
    double precision,dimension(nobs),intent(in)::t00,t10
    double precision,dimension(nsujet),intent(in)::t0dc0,t1dc0
    double precision,dimension(nt),intent(in)::valT

    integer::i,k,t,nsujet_t
    double precision::rl_condt,trace3,min,max,mint,maxt,mindc,maxdc,mintdc,maxtdc
    double precision,dimension(0:(2*nobs))::aux
    double precision,dimension(nsujet)::rlindiv
    double precision,dimension(np,np)::J_cond,mat3
    integer,dimension(nsujet)::indT

    double precision,dimension(nt),intent(out)::rl_cond,epoir
    double precision,dimension(nt*nsujet),intent(out)::contribt
    double precision,dimension(nt),intent(out)::atrisk
    integer,intent(in)::biv_surv0,indic_alpha0,cvpol0 !> ajout biv_surv 12/2026 Hélène
    
    !> ajout biv_surv 12/2026 Hélène - Initialisation des sorties en cas d'erreur
    rl_cond = -1.d9
    epoir = -1.d9
    contribt = 0.d0
    atrisk = 0.d0
    if (biv_surv0.eq.1.and.nobs.ne.nsujet) return ! Une ligne par individu pour le modele bivarie
    if (cvpol0.eq.1.and.nsujet.lt.2) return ! Au moins deux individus pour calculer le CVPOL
  
    ! redefinition des variables du module
    nst = 2
    nva1 = nva10
    nva2 = nva20
    nva = nva1+nva2
    nbintervR = nbintervR0
    nbintervDC = nbintervDC0
    effet = 1
    typeof = typeof0

    nz1 = nz0
    nz2 = nz0

    allocate(c(nobs),cdc(nsujet),ve(nobs,nva1),vedc(nsujet,nva2),zi(-2:nz1+3),ttt(0:nbintervR),tttdc(0:nbintervDC))
    c = c0
    cdc = cdc0
    ve = ve0
    vedc = vedc0
    zi = zi0
    ttt = ttt0
    tttdc = tttdc0

    allocate(t0(nobs),t1(nobs),t0dc(nsujet),t1dc(nsujet),g(nobs))
    t0 = t00
    t1 = t10
    t0dc = t0dc0
    t1dc = t1dc0
    g = groupe0

    allocate(date(0:(2*nobs)),datedc(0:(2*nsujet)))
    date = 0.d0
    datedc = 0.d0 !> ajout
    if (biv_surv0.ne.1) then !> ajout biv_surv 12/2026 Hélène
        maxt = 0.d0
        mint = 0.d0
    
        do i=1,nobs
            if (i.eq.1) then
                mint = t0(i) ! affectation du min juste une fois
            endif
            if (maxt.lt.t1(i)) then
                maxt = t1(i)
            endif
    !         if ((maxt.lt.tU(i)).and.(tU(i).ne.t1(i))) then
    !             maxt = tU(i)
    !         endif
            if (mint.gt.t0(i)) then
                mint = t0(i)
            endif
        end do
    
        maxtdc = 0.d0
        mintdc = 0.d0
        contribt = 0.d0
    
        do i=1,nsujet
            if (i.eq.1) then
                mintdc = t0dc(i) ! affectation du min juste une fois
            endif
            if (maxtdc.lt.t1dc(i)) then
                maxtdc = t1dc(i)
            endif
            if (mintdc.gt.t0dc(i)) then
                mintdc = t0dc(i)
            endif
        end do
    
        min = 1.d-10
        max = maxt
        aux = 0.d0
    
        do i = 1,(2*nobs)
            do k = 1,nobs
                if (t0(k).ge.min) then
                    if(t0(k).lt.max)then
                        max = t0(k)
                    endif
                endif
                if (t1(k).ge.min) then
                    if(t1(k).lt.max)then
                        max = t1(k)
                    endif
                endif
    !             if (tU(k).ne.t1(k)) then
    !                 if((tU(k).ge.min))then
    !                     if (tU(k).lt.max) then
    !                         max = tU(k)
    !                     endif
    !                 endif
    !             endif
            end do
            aux(i) = max
            min = max + 1.d-12 ! pour virer les doublons
            max = maxt
        end do
    
        date(1) = aux(1)
        k = 1
        do i=2,(2*nobs)
            if (aux(i).gt.aux(i-1)) then
                k = k+1
                date(k) = aux(i)
            endif
        end do
        ndate = k
    
        mindc = 0.d0
        maxdc = maxtdc
        aux = 0.d0
    
        do i = 1,(2*nsujet)
            do k = 1,nsujet
                if (t0dc(k).ge.mindc) then
                    if (t0dc(k).lt.maxdc) then
                        maxdc = t0dc(k)
                    endif
                endif
                if (t1dc(k).ge.mindc) then
                    if (t1dc(k).lt.maxdc) then
                        maxdc = t1dc(k)
                    endif
                endif
            end do
            aux(i) = maxdc
            mindc = maxdc + 1.d-12
            maxdc = maxtdc
        end do
    
        datedc(1) = aux(1)
        k = 1
        do i=2,(2*nsujet)
            if (aux(i).gt.aux(i-1)) then
                k = k+1
                datedc(k) = aux(i)
            endif
        end do
        ndatedc = k
    endif
    !> fin de la redefinition des variables du module

    do t=1,nt ! boucle sur les temps de validation

        indT = 0
        nsujet_t = 0
        do i=1,nsujet ! boucle sur les individus
            if (t1dc(i).ge.valT(t)) then
                indT(i) = 1
                nsujet_t = nsujet_t + 1
            end if
        end do

        atrisk(t) = nsujet_t
        J_cond = 0.d0
        rlindiv = 0.d0
        
        !> ajout biv_surv 12/2026 Hélène
        if (nsujet_t.eq.0) goto 5289
        call derivc_condt(b,np,J_cond,rlindiv,nobs,nsujet,indT,valT(t),biv_surv0,indic_alpha0,cvpol0)

        rl_condt = 0.d0
        do i=1,nsujet
            contribt(nsujet*(t-1)+i)=rlindiv(i)
!             write(*,*)rlindiv(i)
            if (rlindiv(i).eq.-1.d9.or..not.ieee_is_finite(rlindiv(i))) then !> ajout 12/2026 Hélène avant :if (rlindiv(i).eq.-1.d9) then
!                 print*,"oups"
                rl_cond(t) = -1.d9
                epoir(t) = -1.d9
                goto 5289
            end if
            rl_condt = rl_condt + rlindiv(i)
        end do

        !> ajout biv_surv 12/2026 Hélène
        rl_cond(t) = -rl_condt/dble(nsujet_t) !mpl
        epoir(t) = 0.d0! Pas de correction CVPOL en validation externe
        if (cvpol0.eq.1) then
            mat3 = MATMUL(H_1,J_cond)
            trace3 = 0.d0
            do k=1,np
                trace3 = trace3 + mat3(k,k)
            end do
        
            epoir(t) = rl_cond(t) + trace3*dble(nsujet)/(dble(nsujet_t)*dble(nsujet-1)) !cvpl
        
        endif

        if (.not.ieee_is_finite(epoir(t))) then !> ajout 12/2026 Hélène avant :if (epoir(t).ne.epoir(t)) then
            epoir(t) = -1.d9
        end if
        if (.not.ieee_is_finite(rl_cond(t))) then !> ajout 12/2026 Hélène avant :if (rl_cond(t).ne.rl_cond(t)) then
            rl_cond(t) = -1.d9
        end if

5289    continue

    end do

    deallocate(c,cdc,ve,vedc,zi,ttt,tttdc,date,datedc)
    deallocate(t0,t1,t0dc,t1dc,g)

    end subroutine cvpl


!-----------------------------------------------------------
!                        derivc_condt
!------------------------------------------------------------
    subroutine derivc_condt(b,m,V,rlindiv,nobs,nsujet,indT,valT,biv_surv0,indic_alpha0,cvpol0) !> ajout biv_surv 12/2026 Hélène
    
    use comon,only:nva !> ajout 12/2026 Hélène
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !> ajout correction erreur derivation 12/2026 Hélène
    implicit none

    integer::m,i,k,id,nsujet,nobs
    double precision::funcpi,thn,th,z,temp1,temp2,valT
    double precision,dimension(m,1)::Uscore,Uscore2
    double precision,dimension(m)::b
    double precision,dimension(m,m)::V
    double precision,dimension(nsujet)::rlindiv
    
    integer,intent(in)::biv_surv0,indic_alpha0,cvpol0 !> ajout biv_surv 12/2026 Hélène
    integer,dimension(nsujet)::indT

    V = 0.d0
    rlindiv = 0.d0
    z = 0.d0
    id = 0

    do i=1,nsujet
        !> ajout correction erreur derivation 12/2026 Hélène
        if (indT(i).ne.1) cycle
            rlindiv(i) = funcpi(nobs,b,m,id,z,id,z,i,1,valT,biv_surv0,indic_alpha0)! Contribution pronostique individuelle
        if (rlindiv(i).eq.-1.d9.or. .not.ieee_is_finite(rlindiv(i))) goto 777
        if (cvpol0.eq.0) cycle! Validation externe : aucune derivee necessaire
    
        Uscore = 0.d0
        Uscore2 = 0.d0
!        if (indT(i).eq.1) then ! contribution de i sachant T
!            rlindiv(i) = funcpi(nobs,b,m,id,z,id,z,i,1,valT)
!!             write(*,*)nsujet,rlindiv(i)
!            if (rlindiv(i).eq.-1.d9) then 
!                V = 0.d0
!                rlindiv = -1.d9
!                goto 777
!            end if
!        end if

        do k=1,m
           
            if (k.eq.m-nva-indic_alpha0.and.b(k).eq.0.d0) cycle !> ajout 12/2026 Hélène - Derivee nulle pour le parametre de variance lorsque sa racine carree est exactement nulle
            
            th = 1.d-6
            
            !> ajout correction erreur derivation 12/2026 Hélène
            thn = -th ! avant: thn = -1.D0*th
            
            ! Derivees de la contribution pronostique
            temp1 = funcpi(nobs,b,m,k,th,id,z,i,1,valT,biv_surv0,indic_alpha0)
            temp2 = funcpi(nobs,b,m,k,thn,id,z,i,1,valT,biv_surv0,indic_alpha0)

            if (temp1.eq.-1.d9.or.temp2.eq.-1.d9.or. &
                .not.ieee_is_finite(temp1).or. &
                .not.ieee_is_finite(temp2)) goto 777

            Uscore(k,1) = -(temp1-temp2)/(2.d0*th)

            ! Derivees de la vraisemblance complete
            temp1 = funcpi(nobs,b,m,k,th,id,z,i,2,valT,biv_surv0,indic_alpha0)
            temp2 = funcpi(nobs,b,m,k,thn,id,z,i,2,valT,biv_surv0,indic_alpha0)

            if (temp1.eq.-1.d9.or.temp2.eq.-1.d9.or. &
                .not.ieee_is_finite(temp1).or. &
                .not.ieee_is_finite(temp2)) goto 777

            Uscore2(k,1) = -(temp1-temp2)/(2.d0*th)

        end do
        
        ! Verification des deux vecteurs de scores
        if (.not.all(ieee_is_finite(Uscore)).or. &
            .not.all(ieee_is_finite(Uscore2))) goto 777

        V = V + MATMUL(Uscore,transpose(Uscore2))

        if (.not.all(ieee_is_finite(V))) goto 777

    end do
    return
  
777 continue
! Ne jamais retourner un MPOL partiel ou un CVPOL
    ! sans correction apres un echec de derivation
    V = 0.d0
    rlindiv = -1.d9
    return
  
    end subroutine derivc_condt


!-----------------------------------------------------------
!                        FUNCPI
!------------------------------------------------------------

    double precision function funcpi(nobs,b,np,id,thi,jd,thj,i,choix,valT,biv_surv0,indic_alpha0) !> ajout biv_surv 12/2026 Hélène
    
    !use comon,only:typeof,stra,c,cdc,nva1,nva2,nva,nst,nbintervR,nbintervDC,ve,effet,nz1,nz2, &
    !zi,ttt,date,datedc,ndate,ndatedc,vedc,t0,t1,t1dc,tttdc,g
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !> ajout 12/2026 Hélène
    implicit none

    integer::np,id,jd,i,nobs,choix
    double precision::thi,thj,valT
    double precision,dimension(np)::b,bh
    double precision::integrale1,integrale2,epoce_biv_loglik !> ajout biv_surv 12/2026 Hélène
    integer,intent(in)::biv_surv0,indic_alpha0 !> ajout biv_surv 12/2026 Hélène

    bh = b
    if (id.ne.0) bh(id)=bh(id)+thi
    if (jd.ne.0) bh(jd)=bh(jd)+thj
    
    !> ajout biv_surv 12/2026 Hélène
    if (biv_surv0.eq.1) then
        funcpi = epoce_biv_loglik(bh,np,i,nobs,choix,valT,indic_alpha0,0) ! 0 pour Gammma
        return
    endif

    if (choix.eq.1) then
        integrale1 = 0.d0
        call gaulagEpoce(integrale1,1,bh,np,i,nobs,valT,0,indic_alpha0)
        integrale2 = 0.d0
        call gaulagEpoce(integrale2,2,bh,np,i,nobs,valT,0,indic_alpha0)
        
        !> ajout biv_surv 12/2026 Hélène
        !funcpi = integrale1/integrale2 ! conditionnellement aux reccurences
        if (.not.ieee_is_finite(integrale1).or..not.ieee_is_finite(integrale2) &
            .or.integrale1.le.0.d0.or.integrale2.le.0.d0) then
            funcpi = -1.d9
            return
        end if
        funcpi = dlog(integrale1)-dlog(integrale2)
        
    else
        integrale1 = 0.d0
        call gaulagEpoce(integrale1,1,bh,np,i,nobs,valT,1,indic_alpha0)
        
        !> ajout biv_surv 12/2026 Hélène
        !funcpi = integrale1
        if (.not.ieee_is_finite(integrale1).or.integrale1.le.0.d0) then
            funcpi = -1.d9
            return
        end if
        funcpi = dlog(integrale1)       
    endif
    if (.not.ieee_is_finite(funcpi).or.abs(funcpi).gt.1.d30) then ! avant ((funcpi.ne.funcpi).or.(abs(funcpi).gt.1.d30))
        funcpi = -1.d9
    end if
    !funcpi = dlog(funcpi)
    return

    end function funcpi

!------------------------------------------------------------
!------------------------------------------------------------

    subroutine gaulagEpoce(ss,choix,bh,np,i,nobs,valT,all,indic_alpha0) !> ajout biv_surv 12/2026 Hélène

    use donnees,only:w,x
    use comon,only:nva !> ajout 12/2026 Hélène
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite !> ajout 12/2026 Hélène

    implicit none

    integer,intent(in)::np,choix,i,nobs,all
    double precision,intent(in)::valT
    double precision,dimension(np),intent(in)::bh
    double precision ::auxfunca,func1E,func2E
    external::func1E,func2E
    integer::j
    double precision,intent(out)::ss
    integer,intent(in)::indic_alpha0 !> ajout biv_surv 12/2026 Hélène
    
    !> ajout 12/2026 Hélène - Sans variance de fragilite : omega = 1
    if (bh(np-nva-indic_alpha0)**2.eq.0.d0) then
        if (choix.eq.1) then
            ss = func1E(1.d0,bh,np,i,nobs,valT,all,indic_alpha0)
        else if (choix.eq.2) then
            ss = func2E(1.d0,bh,np,i,nobs,valT,indic_alpha0)
        else
            ss = -1.d9
        endif
        return
    endif

    ss = 0.d0
    do j=1,20
        if (choix.eq.1) then
            auxfunca = func1E(x(j),bh,np,i,nobs,valT,all,indic_alpha0)
        else if (choix.eq.2) then 
            auxfunca = func2E(x(j),bh,np,i,nobs,valT,indic_alpha0)
            
        !> ajout 12/2026 Hélène
            !ss = ss+w(j)*(auxfunca)
        else 
            ss = -1.d9
            return
        endif
        if (.not.ieee_is_finite(auxfunca).or.auxfunca.lt.0.d0) then
            ss = -1.d9
            return
        endif
        ss = ss+w(j)*auxfunca
        !> fin ajout
    end do
    return

    end subroutine gaulagEpoce

!==================================================================

    double precision function func1E(frail,bh,np,i,nobs,valT,all, & ! integrale 1 au numerateur
                                     indic_alpha0) !> ajout biv_surv 12/2026 Hélène
    ! recurrences + deces
    !use comon,only:stra
    use comon,only:typeof,nst,nbintervR,nbintervDC,nva,ve,effet,nz1,nz2, &
    zi,ttt,c,date,datedc,ndate,ndatedc,nva1,nva2,vedc,t0,t1,t1dc,tttdc,g,cdc

    IMPLICIT NONE

    double precision,intent(in)::frail,valT
    integer,intent(in)::i,nobs,np,all
    double precision,dimension(np),intent(in)::bh
    integer::n,k,j,gg
    double precision,dimension(-2:np)::the1,the2
    double precision,dimension(np)::betacoef
    double precision::betaR,etaR,betaD,etaD
    double precision::vet,vet2,alpha,theta
    double precision,dimension(2)::su,sut1,sut0,sudc
    double precision::lam,lamdc,temp, tempscl
    double precision::logGammaJ
    integer,intent(in)::indic_alpha0 !> ajout biv_surv 12/2026 Hélène

    
    su = 0.d0 
    sut1 = 0.0d0 
    sut0 = 0.d0 
    sudc = 0.d0 
    n = 0
    betaR = 0.d0
    etaR = 0.d0
    betaD = 0.d0
    etaD = 0.d0

    if (indic_alpha0.eq.0) then !> ajout biv_surv 12/2026 Hélène
        theta = bh(np-nva-indic_alpha0)**2 ! Gamma
        alpha = 1.d0
    else
        theta = bh(np-nva-1)*bh(np-nva-1)
        alpha = bh(np-nva)
    endif

    select case(typeof)
        case(0)
            if (indic_alpha0.eq.0) then !> ajout biv_surv 12/2026 Hélène
                n = (np-nva-indic_alpha0-1)/nst ! Nombre de coefficients de splines par risque de base
            else
                n = (np-nva-effet-1)/nst
            endif
            
            do k=1,n
                the1(k-3) = (bh(k))*(bh(k))
                j = n+k
                the2(k-3) = (bh(j))*(bh(j))
            end do
        case(1)
            betacoef = 0.d0
            do k=1,(nbintervR+nbintervDC)
                betacoef(k) = bh(k)**2
            end do
        case(2)
            betaR = bh(1)**2
            etaR = bh(2)**2
            betaD = bh(3)**2
            etaD = bh(4)**2
    end select

    func1E = 1.d0

! ------------ Reccurent ------------- !

    do k=1,nobs ! toutes les recurrences pour l'individu i
        if (g(k).eq.i) then

            if ((t1(k).gt.valT).and.(all.eq.0)) then ! si on veut filtrer les recurrences (all = 0)
                goto 7                               ! et si la recurrence est apres t, on sort de la boucle
            endif

            if(nva1.gt.0)then
                vet = 0.d0
                do j=1,nva1
                    vet = vet + bh(np-nva+j)*dble(ve(k,j))
                end do
                vet = dexp(vet)
            else
                vet = 1.d0
            endif

            ! CALCUL DE LA SURVIE
            select case(typeof)
                case(0)
                      call susps(t1(k),the1,nz1,temp,lam,zi)
                      sut1(1) = temp
                      call susps(t0(k),the1,nz1,temp,lam,zi)
                      sut0(1) = temp
                case(1)
                    call survival_cpm(t1(k),bh,nst,nbintervR,ttt,sut1)
                    call survival_cpm(t0(k),bh,nst,nbintervR,ttt,sut0)
               case(2)
                    sut1(1) = dexp(-(t1(k)/etaR)**betaR)
                    sut0(1) = dexp(-(t0(k)/etaR)**betaR)
            end select

            func1E = func1E * (sut1(1)/sut0(1))**(frail*vet)

            if ((func1E.ne.func1E).or.(abs(func1E).gt.1.d30)) then
                func1E = -1.d9
!                 print*,"1"
                goto 1000
            end if

            ! CALCUL DU RISQUE
            if (c(k).eq.1) then
                select case(typeof)
                    case(0)
                        call susps(t1(k),the1,nz1,tempscl,lam,zi)
                        su = tempscl
                        if (t1(k).eq.date(ndate)) then
                            lam = 4.d0*the1(n-2-1)/(zi(n-2)-zi(n-2-1))
                        endif
                    case(1)
                        do gg=1,nbintervR
                            if ((t1(k).ge.ttt(gg-1)).and.(t1(k).lt.ttt(gg))) then
                                lam = betacoef(gg)
                            end if
                        end do
                        if (t1(k).ge.ttt(nbintervR)) then
                            lam = betacoef(nbintervR)
                        end if
                    case(2)
                        if (t1(k).eq.0.d0) t1(k) = 1d-12 ! utile car log(0) => -Inf
                        ! ecriture en exp(log) pour virer l'exposant
                        lam = (betaR*dexp((betaR-1.d0)*dlog(t1(k)))/(etaR**betaR))
                end select

                func1E = func1E * frail*lam*vet

                if ((func1E.ne.func1E).or.(abs(func1E).gt.1.d30)) then
                    func1E = -1.d9
!                     print*,"2"
                    goto 1000
                end if
            endif
        endif

7   continue

    end do

! ------------ Death ------------- !

    if(nva2.gt.0)then
        vet2 = 0.d0
        do j=1,nva2
            vet2 = vet2 + bh(np-nva2+j)*dble(vedc(i,j))
        end do
        vet2 = dexp(vet2)
    else
        vet2 = 1.d0
    endif

    ! CALCUL DE LA SURVIE
    select case(typeof)
        case(0)
              call susps(t1dc(i),the2,nz2,temp,lamdc,zi)
              sudc(2) = temp
        case(1)
            call survivalj_cpm(t1dc(i),bh,nbintervR,nbintervDC,ttt,tttdc,sudc)
        case(2)
            sudc(2) = dexp(-(t1dc(i)/etaD)**betaD)
    end select

    func1E = func1E * sudc(2)**(frail**alpha * vet2)

    if ((func1E.ne.func1E).or.(abs(func1E).gt.1.d30)) then
        func1E = -1.d9
!         print*,"3",func1E,i,t1dc(i),the2,nz2,zi,nst
        goto 1000
    end if

    ! CALCUL DU RISQUE
    if (cdc(i).eq.1) then
        select case(typeof)
            case(0)
                call susps(t1dc(i),the2,nz2,tempscl,lamdc,zi)
                sudc = tempscl
                if (t1dc(i).eq.datedc(ndatedc)) then
                    lamdc = 4.d0*the2(n-2-1)/(zi(n-2)-zi(n-2-1))
                endif
            case(1)
                do gg=1,nbintervDC
                    if ((t1dc(i).ge.tttdc(gg-1)).and.(t1dc(i).lt.tttdc(gg))) then
                        lamdc = betacoef(gg+nbintervR)
                    end if
                end do
                if (t1dc(i).ge.tttdc(nbintervDC)) then
                    lamdc = betacoef(nbintervDC+nbintervR)
                end if
            case(2)
                if (t1dc(i).eq.0.d0) t1dc(i) = 1d-12
                lamdc = (betaD*dexp((betaD-1.d0)*dlog(t1dc(i)))/(etaD**betaD))
        end select

        func1E = func1E * frail**alpha * lamdc*vet2

        if ((func1E.ne.func1E).or.(abs(func1E).gt.1.d30)) then
            func1E = -1.d9
!             print*,"4"
            goto 1000
        end if
    endif
    
    if (theta.eq.0.d0) return  !> ajout 12/2026 Hélène
  
    ! densite de la loi gamma pour les effets aleatoires
    !avant :func1E = func1E * (frail**(1.d0/theta-1.d0)*dexp(-frail/theta))/(dexp(logGammaJ(1.d0/theta))*theta**(1.d0/theta))
    !> ajout 12/2026 Hélène - limitation numérique pour alpha fixé à 1
    func1E = func1E * dexp( &
        (1.d0/theta-1.d0)*dlog(frail) &
        - frail/theta &
        - logGammaJ(1.d0/theta) &
        - dlog(theta)/theta )
        
        
1000 continue

    return

    end function func1E

!==================================================================

    double precision function func2E(frail,bh,np,i,nobs,valT, &! integrale 2 au denominateur
                                     indic_alpha0) !> ajout biv_surv 12/2026 Hélène
    ! recurrences

    !use comon,only:stra,datedc,ndatedc,t1dc,cdc
    use comon,only:typeof,nst,nbintervR,nbintervDC,nva,ve,effet,nz1,nz2, &
    zi,ttt,c,date,ndate,nva1,nva2,vedc,t0,t1,tttdc,g

    IMPLICIT NONE

    double precision,intent(in)::frail,valT
    integer,intent(in)::i,nobs,np
    double precision,dimension(np),intent(in)::bh
    integer::n,k,j,gg
    double precision,dimension(-2:np)::the1,the2
    double precision,dimension(np)::betacoef
    double precision::betaR,etaR,betaD,etaD
    double precision::vet,vet2,alpha,theta
    double precision,dimension(2)::su,sut1,sut0,sudc
    double precision::lam,lamdc,temp, tempscl
    double precision::logGammaJ
    integer,intent(in)::indic_alpha0 !> ajout biv_surv 12/2026 Hélène

    n = 0
    betaR = 0.d0
    etaR = 0.d0
    betaD = 0.d0
    etaD = 0.d0
    sudc = 0.d0 
    su = 0.0d0 
    sut1 = 0.0d0 
    sut0 = 0.0d0 

    if (indic_alpha0.eq.0) then !> ajout biv_surv 12/2026 Hélène
        theta = bh(np-nva-indic_alpha0)**2 ! Gamma
        alpha = 1.d0
    else
        theta = bh(np-nva-1)*bh(np-nva-1)
        alpha = bh(np-nva)
    endif
  
    select case(typeof)
        case(0)
            if (indic_alpha0.eq.0) then !> ajout biv_surv 12/2026 Hélène
                n = (np-nva-indic_alpha0-1)/nst ! Nombre de coefficients de splines par risque de base
            else
                n = (np-nva-effet-1)/nst
            endif
            do k=1,n
                the1(k-3) = (bh(k))*(bh(k))
                j = n+k
                the2(k-3) = (bh(j))*(bh(j))
            end do
        case(1)
            betacoef = 0.d0
            do k=1,(nbintervR+nbintervDC)
                betacoef(k) = bh(k)**2
            end do
        case(2)
            betaR = bh(1)**2
            etaR = bh(2)**2
            betaD = bh(3)**2
            etaD = bh(4)**2
    end select

    func2E = 1.d0

! ------------ Reccurent ------------- !

    do k=1,nobs ! toutes les recurrences pour l'individu i
        if ((g(k).eq.i).and.(t1(k).le.valT)) then

            if(nva1.gt.0)then
                vet = 0.d0
                do j=1,nva1
                    vet = vet + bh(np-nva+j)*dble(ve(k,j))
                end do
                vet = dexp(vet)
            else
                vet = 1.d0
            endif

            ! CALCUL DE LA SURVIE
            select case(typeof)
                case(0)
                      call susps(t1(k),the1,nz1,temp,lam,zi)
                      sut1(1) = temp
                      call susps(t0(k),the1,nz1,temp,lam,zi)
                      sut0(1) = temp
                case(1)
                    call survival_cpm(t1(k),bh,nst,nbintervR,ttt,sut1)
                    call survival_cpm(t0(k),bh,nst,nbintervR,ttt,sut0)
               case(2)
                    sut1(1) = dexp(-(t1(k)/etaR)**betaR)
                    sut0(1) = dexp(-(t0(k)/etaR)**betaR)
            end select

            func2E = func2E * (sut1(1)/sut0(1))**(frail*vet)

            if ((func2E.ne.func2E).or.(abs(func2E).gt.1.d30)) then
!                 print*,"1",func2E
                func2E = -1.d9
                goto 1000
            end if

            ! CALCUL DU RISQUE
            if (c(k).eq.1) then
                select case(typeof)
                    case(0)
                        call susps(t1(k),the1,nz1,tempscl,lam,zi)
                            su = tempscl
                        if (t1(k).eq.date(ndate)) then
                            lam = 4.d0*the1(n-2-1)/(zi(n-2)-zi(n-2-1))
                        endif
                    case(1)
                        do gg=1,nbintervR
                            if ((t1(k).ge.ttt(gg-1)).and.(t1(k).lt.ttt(gg))) then
                                lam = betacoef(gg)
                            end if
                        end do
                        if (t1(k).ge.ttt(nbintervR)) then
                            lam = betacoef(nbintervR)
                        end if
                    case(2)
                        if (t1(k).eq.0.d0) t1(k) = 1d-12 ! utile car log(0) => -Inf
                        ! ecriture en exp(log) pour virer l'exposant
                        lam = (betaR*dexp((betaR-1.d0)*dlog(t1(k)))/(etaR**betaR))
                end select

                func2E = func2E * frail*lam*vet

                if ((func2E.ne.func2E).or.(abs(func2E).gt.1.d30)) then
                    func2E = -1.d9
!                     print*,"2"
                    goto 1000
                end if
            endif
        endif
    end do

! ------------ Death ------------- !

    if(nva2.gt.0)then
        vet2 = 0.d0
        do j=1,nva2
            vet2 = vet2 + bh(np-nva2+j)*dble(vedc(i,j))
        end do
        vet2 = dexp(vet2)
    else
        vet2 = 1.d0
    endif

    ! CALCUL DE LA SURVIE
    select case(typeof)
        case(0)
              call susps(valT,the2,nz2,temp,lamdc,zi)
              sudc(2) = temp
        case(1)
            call survivalj_cpm(valT,bh,nbintervR,nbintervDC,ttt,tttdc,sudc)
        case(2)
            sudc(2) = dexp(-(valT/etaD)**betaD)
    end select

    func2E = func2E * sudc(2)**(frail**alpha * vet2)

    if ((func2E.ne.func2E).or.(abs(func2E).gt.1.d30)) then
        func2E = -1.d9
!         print*,"3",func2E,i,valT,the2,nz2,zi,nst
        goto 1000
    end if
    
    if (theta.eq.0.d0) return  !> ajout 12/2026 Hélène
  
    ! densite de la loi gamma pour les effets aleatoires
    ! avant : func2E = func2E * (frail**(1.d0/theta-1.d0)*dexp(-frail/theta))/(dexp(logGammaJ(1.d0/theta))*theta**(1.d0/theta))
    !> ajout 12/2026 Hélène - limitation numérique pour alpha fixé à 1
    func2E = func2E * dexp( &
        (1.d0/theta-1.d0)*dlog(frail) &
        - frail/theta &
        - logGammaJ(1.d0/theta) &
        - dlog(theta)/theta )

1000 continue

    return

    end function func2E


!> ajout biv_surv 12/2026 Hélène
! ============================================================
! Integration analytique de la frailty Gamma pour biv_surv
! log I(m,C) = log E[omega**m * exp(-omega*C)]
! ============================================================
double precision function epoce_biv_gamma_logint(theta,m,C) result(res)

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none

    integer,intent(in)::m
    double precision,intent(in)::theta,C
    double precision::x,f

    res=ieee_value(0.d0,ieee_quiet_nan)

    if (.not.ieee_is_finite(theta).or..not.ieee_is_finite(C)) return
    if (theta.lt.0.d0.or.C.lt.0.d0.or.m.lt.0.or.m.gt.2) return

    x=theta*C
    if (.not.ieee_is_finite(x)) return

    ! Approximation stable de log(1+x)/x
    if (x.lt.1.d-4) then
        f=1.d0-x/2.d0+x*x/3.d0-x*x*x/4.d0 ! Developpement de Taylor lorsque x est proche de zero
    else
        f=log(1.d0+x)/x ! f = log(1+theta*C)/(theta*C)
    endif

    res=-C*f-dble(m)*(x*f) ! log I(m,C) = -(1/theta+m)*log(1+theta*C)

    if (m.eq.2) res=res+log(1.d0+theta) ! Pour m=2 : rapport des fonctions Gamma egal a 1+theta

end function epoce_biv_gamma_logint


!> ajout biv_surv 12/2026 Hélène
! ============================================================
! FONCTION 1 : epoce_biv_loglik
!
! choix = 1 : log-contribution pronostique
! choix = 2 : log-vraisemblance marginale complete
!
! logn = 0 : Gamma analytique
! logn = 1 : Log-normal par Gauss-Hermite
! ============================================================

double precision function epoce_biv_loglik(bh,np,i,nobs,choix,valT,indic_alpha0,logn) result(res)

    use comon,only:nva,nva1,nva2,ve,vedc,t0,t1,t0dc,t1dc,c,cdc,g
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer,intent(in)::np,i,nobs,choix,indic_alpha0,logn
    double precision,intent(in)::bh(np),valT

    integer::J,Jfull,deltaD

    double precision::q,Tfull,theta,rr,rd,ANq,ANfull,ADt,ADfull, &
                      hazN,hazD,haz,Cnum,Cden,lognum,logden, &
                      logevents,candidate,etaN,etaD

    double precision,external::epoce_biv_gamma_logint
    logical::ok

    res = -1.d9! Code d'erreur par defaut

    ! Verification des arguments et des donnees
    if (indic_alpha0.ne.0.or.(choix.ne.1.and.choix.ne.2)) return
    if (logn.ne.0.and.logn.ne.1) return
    if (i.lt.1.or.i.gt.nobs.or.nobs.ne.size(t1dc)) return
    if (np-nva.lt.2.or..not.all(ieee_is_finite(bh))) return
    if (nva.ne.nva1+nva2) return
    if (g(i).ne.i.or.t0(i).ne.0.d0.or.t0dc(i).ne.0.d0) return

    Jfull = c(i) ! Nombre total d'evenements non terminaux
    deltaD = cdc(i) ! indicateur de deces
    if (Jfull.lt.0.or.Jfull.gt.1.or.deltaD.lt.0.or.deltaD.gt.1) return

    Tfull = t1dc(i)

    if (.not.all(ieee_is_finite([Tfull,t1(i),valT]))) return
    if (t1(i).le.0.d0.or.t1(i).gt.Tfull.or.valT.lt.0.d0) return
    if (Jfull.eq.0.and.t1(i).ne.Tfull) return! Sans evenement non terminal, exposition jusqu'au suivi terminal
    if (choix.eq.1.and.valT.gt.Tfull) return

    ! Variance de frailty et risques relatifs
    ! Gamma : theta
    ! LogN  : variance de log(omega)
    ! Alpha est fixe a 1 et n'est pas present dans bh
    theta = bh(np-nva)**2
    if (.not.ieee_is_finite(theta)) return

    etaN = 0.d0
    etaD = 0.d0

    if (nva1.gt.0) then
        etaN = dot_product(bh(np-nva+1:np-nva2),ve(i,:))
    endif

    if (nva2.gt.0) then
        etaD = dot_product(bh(np-nva2+1:np),vedc(i,:))
    endif

    if (.not.all(ieee_is_finite([etaN,etaD]))) return
    if (max(etaN,etaD).gt.log(huge(1.d0))) return

    rr = exp(etaN)
    rd = exp(etaD)

    ! Suivi terminal complet
    ! Lambda_i(T_i*) et lambda_i(T_i*)
    call epoce_biv_base(Tfull,bh,np,2,ADfull,hazD,ok)

    if (.not.ok) return
    ADfull = ADfull*rd
    logevents = 0.d0

    ! Contribution du risque instantane terminal - Uniquement lorsque le deces est observe
    if (deltaD.eq.1) then
        if (hazD.le.0.d0) return
        logevents = log(hazD)+etaD
    endif

    ! Contribution pronostique au landmark
    if (choix.eq.1) then
        q = min(valT,t1(i)) ! Arret de l'exposition non terminale au premier evenement : q = min(t,T_N)
        J = 0 ! Nombre d'evenements observes au landmark
        if (Jfull.eq.1.and.t1(i).le.valT) J = 1
        call epoce_biv_base(q,bh,np,1,ANq,haz,ok) ! Risque cumule non terminal jusqu'a q
        if (.not.ok) return
        call epoce_biv_base(valT,bh,np,2,ADt,haz,ok) ! Risque cumule terminal jusqu'au landmark
        if (.not.ok) return
        ANq = ANq*rr ! Passage des risques de base aux risques individuels
        ADt = ADt*rd ! Passage des risques de base aux risques individuels

        ! Expositions cumulees du numerateur et du denominateur
        Cnum = ANq+ADfull
        Cden = ANq+ADt

        if (.not.all(ieee_is_finite([Cnum,Cden]))) return
        if (logn.eq.0) then ! Integration sur la frailty
            ! Gamma : calcul analytique
            lognum = epoce_biv_gamma_logint(theta,J+deltaD,Cnum)
            logden = epoce_biv_gamma_logint(theta,J,Cden)
        else! Log-normal : integration numerique Gauss-Hermite
            call gauherEpoce(lognum,3,bh,np,i,nobs,valT,0,1,indic_alpha0,J+deltaD,Cnum)
            call gauherEpoce(logden,3,bh,np,i,nobs,valT,0,1,indic_alpha0,J,Cden)
        endif
        candidate = logevents+lognum-logden ! Le risque instantane non terminal se simplifieentre numerateur et denominateur

    ! Vraisemblance marginale complete -> derivees du CVPOL
    else
        call epoce_biv_base(t1(i),bh,np,1,ANfull,hazN,ok)
        if (.not.ok) return
        ANfull = ANfull*rr
        if (Jfull.eq.1) then ! Risque instantane non terminal si evenement observe
            if (hazN.le.0.d0) return
            logevents = logevents+log(hazN)+etaN
        endif
        Cnum = ANfull+ADfull
        if (.not.ieee_is_finite(Cnum)) return
        if (logn.eq.0) then
            lognum = epoce_biv_gamma_logint(theta,Jfull+deltaD,Cnum)
        else
            call gauherEpoce(lognum,3,bh,np,i,nobs,valT,0,1,indic_alpha0,Jfull+deltaD,Cnum)
        endif
        candidate = logevents+lognum
    endif

    if (ieee_is_finite(candidate).and.abs(candidate).lt.1.d30) res = candidate ! Retour de la log-vraisemblance
end function epoce_biv_loglik

!> ajout biv_surv 12/2026 Hélène
! ============================================================
! FONCTION 2 : epoce_biv_base
!
! Calcul du risque cumule de base H(s) et du risque instantane de base haz(s)
!
! process = 1 : non terminal
! process = 2 : terminal
!
! typeof = 0 : Splines
! typeof = 1 : Piecewise
! typeof = 2 : Weibull
! ============================================================

subroutine epoce_biv_base(s,bh,np,process,H,haz,ok)

    use comon,only:typeof,nva,nz1,nz2,zi,nbintervR,nbintervDC,ttt,tttdc
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer,intent(in)::np,process
    double precision,intent(in)::s,bh(np)
    double precision,intent(out)::H,haz
    logical,intent(out)::ok
    integer::n,k,offset,nb
    double precision::coef(np),breaks(0:np),shape,scale,ls,lh

    ok = .false.
    H = 0.d0
    haz = 0.d0

    if (.not.ieee_is_finite(s).or.s.lt.0.d0) return
    if (process.ne.1.and.process.ne.2) return

    select case(typeof)
    case(0) ! SPLINES
        n = nz1+2
        if (nz1.ne.nz2.or.nz1.lt.4.or.np-nva-1.ne.2*n) return
        offset = (process-1)*n ! Position des coefficients du risque de base
        coef(1:n) = bh(offset+1:offset+n)**2 ! Coefficients positifs par transformation carree
        call epoce_biv_spline(s,coef(1:n),nz1,zi,H,haz,ok)
        return
      
    case(1) ! PIECEWISE
        if (nbintervR.lt.1.or.nbintervDC.lt.1.or.np-nva-1.ne.nbintervR+nbintervDC) return
        if (process.eq.1) then
            nb = nbintervR
            offset = 0
            breaks(0:nb) = ttt
        else
            nb = nbintervDC
            offset = nbintervR
            breaks(0:nb) = tttdc
        endif
        coef(1:nb) = bh(offset+1:offset+nb)**2
        if (.not.all(ieee_is_finite(breaks(0:nb)))) return
        if (breaks(0).ne.0.d0.or.s.gt.breaks(nb)) return ! Pas d'extrapolation au-dela des intervalles ajustes
        if (any(breaks(1:nb).lt.breaks(0:nb-1))) return

        do k=1,nb
            H = H+coef(k)*max(0.d0,min(s,breaks(k))-breaks(k-1)) ! Risque cumule : somme des expositions
            ! Convention aux coupures identique a funcpajcpm
            if (process.eq.1) then
                if (s.ge.breaks(k-1).and.s.lt.breaks(k)) haz = coef(k)
            else
                if (s.gt.breaks(k-1).and.s.le.breaks(k)) haz = coef(k)
            endif
        end do
        if (process.eq.1.and.s.eq.breaks(nb)) haz = coef(nb)
        if (process.eq.2.and.s.eq.0.d0) haz = coef(1)
        
    case(2) ! WEIBULL
        if (np-nva-1.ne.4) return
        offset = 2*(process-1)

        shape = bh(offset+1)**2
        scale = bh(offset+2)**2

        if (.not.all(ieee_is_finite([shape,scale]))) return
        if (shape.le.0.d0.or.scale.le.0.d0) return
        if (s.gt.0.d0) then
            ls = log(s)-log(scale)
            lh = log(shape)-log(scale)+(shape-1.d0)*ls
            if (shape*ls.gt.log(huge(1.d0)).or.lh.gt.log(huge(1.d0))) return
            H = exp(shape*ls);! H(s) = (s/scale)**shape
            haz = exp(lh) ! haz(s) = shape/scale * (s/scale)**(shape-1)
        endif
        ! A t=0, seul H(0)=0 est utilise - le risque instantane en zero n'est pas necessaire
    case default
        return
    end select
    ok = all(ieee_is_finite([H,haz])).and.H.ge.0.d0.and.haz.ge.0.d0
    
end subroutine epoce_biv_base

!> ajout biv_surv 12/2026 Hélène
! ============================================================
! FONCTION 3 : epoce_biv_spline
!
! Calcul direct du risque cumule et instantane par splines
!
! Risque instantane = somme coef(k)*M_k(s)
! Risque cumule     = somme coef(k)*I_k(s)
!
! Fonction propre a EPOCE, sans appel a prediction.f90
! ============================================================

subroutine epoce_biv_spline(s,coef,nz,knots,H,haz,ok)

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer,intent(in)::nz
    double precision,intent(in)::s,coef(nz+2),knots(-2:nz+3)
    double precision,intent(out)::H,haz
    logical,intent(out)::ok
    integer::j,k
    double precision::ht,htm,h2t,ht2,ht3,hht,width,hh,h2,h3,h4
    double precision::h3m,h2n,hn,hh3,hh2
    double precision::mm3,mm2,mm1,mm,im3,im2,im1,im

    ok = .false.
    H = 0.d0
    haz = 0.d0

    ! Verification des noeuds et des coefficients
    if (.not.all(ieee_is_finite(knots)).or..not.all(ieee_is_finite(coef))) return
    if (any(knots(-1:nz+3).lt.knots(-2:nz+2))) return
    if (knots(1).ne.0.d0.or.s.lt.knots(1).or.s.gt.knots(nz)) return
    if (knots(nz).le.knots(nz-1)) return

    ! Dernier noeud
    if (s.eq.knots(nz)) then
        H = sum(coef)
        haz = 4.d0*coef(nz+2)/(knots(nz)-knots(nz-1))
    else ! Recherche de l'intervalle contenant s
        j = 0
        do k=1,nz-1
            if (s.ge.knots(k).and.s.lt.knots(k+1)) then
                j = k
                exit
            endif
        end do
        if (j.eq.0) return

        ! Quantites intermediaires pour les splines cubiques
        ht = s-knots(j)
        htm = s-knots(j-1)
        h2t = s-knots(j+2)
        ht2 = knots(j+1)-s
        ht3 = knots(j+3)-s
        hht = s-knots(j-2)

        width = knots(j+1)-knots(j)
        hh = knots(j+1)-knots(j-1)
        h2 = knots(j+2)-knots(j)
        h3 = knots(j+3)-knots(j)
        h4 = knots(j+4)-knots(j)

        h3m = knots(j+3)-knots(j-1)
        h2n = knots(j+2)-knots(j-1)
        hn = knots(j+1)-knots(j-2)
        hh3 = knots(j+1)-knots(j-3)
        hh2 = knots(j+2)-knots(j-2)

        ! M-splines : risque instantane
        mm3 = 4.d0*ht2**3/(width*hh*hn*hh3)
        mm2 = 4.d0*hht*ht2**2/(hh2*hh*width*hn) &
              -4.d0*h2t*htm*ht2/(hh2*h2n*hh*width) &
              +4.d0*h2t**2*ht/(hh2*h2*width*h2n)
        mm1 = 4.d0*htm**2*ht2/(h3m*h2n*hh*width) &
              -4.d0*htm*ht*h2t/(h3m*h2n*width*h2) &
              +4.d0*ht3*ht**2/(h3m*h3*h2*width)
        mm = 4.d0*ht**3/(h4*h3*h2*width)

        ! I-splines : risque cumule
        im3 = 0.25d0*((s-knots(j-3))*mm3+hh2*mm2+h3m*mm1+h4*mm)
        im2 = 0.25d0*(hht*mm2+h3m*mm1+h4*mm)
        im1 = 0.25d0*(htm*mm1+h4*mm)
        im = 0.25d0*ht*mm

        H = sum(coef(1:j-1)) + dot_product(coef(j:j+3),[im3,im2,im1,im]) ! Somme des splines integrees
        haz = dot_product(coef(j:j+3),[mm3,mm2,mm1,mm]) ! Somme des M-splines
    endif
    
    if (.not.all(ieee_is_finite([H,haz]))) return ! Verification numerique
    if (H.lt.-1.d-12.or.haz.lt.-1.d-12) return ! Correction des petites erreurs d'arrondi seulement

    H = max(0.d0,H)
    haz = max(0.d0,haz)
    ok = .true.

end subroutine epoce_biv_spline





