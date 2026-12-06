!  CGEEVX_D: Forward-mode differentiated CGEEVX (expert version of CGEEV)
!
!  Uses the same perturbation theory formula as CGEEV for derivatives.
!
!  =====================================================================
SUBROUTINE CGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, &
                    vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, &
                    rconde, rcondv, work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE
  ! Left and right eigenvector derivatives via Giles (2008), Sec. 6.

  ! Arguments
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  REAL, INTENT(OUT) :: abnrm
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(IN) :: ad(lda, *)
  COMPLEX, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  COMPLEX, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  REAL, INTENT(OUT) :: scale(*), rconde(*), rcondv(*)
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(*), rworkd(*)

  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0e0, 0.0e0)
  COMPLEX, PARAMETER :: CONE = (1.0e0, 0.0e0)
  REAL, PARAMETER :: EIG_TOL = 1.0e-5
  REAL, PARAMETER :: DEF_TOL = 1.0e-7

  ! Local
  INTEGER :: i, j, k, lwmin
  COMPLEX :: uv, udav, diff, numer, coef
  LOGICAL :: compute_vl, compute_vr
  COMPLEX, ALLOCATABLE :: dA_vr(:,:), dAh_vl(:,:), uv_vec(:)

  LOGICAL :: LSAME
  EXTERNAL :: CGEEVX, LSAME, CGEMM

  compute_vl = LSAME(jobvl, 'V')
  compute_vr = LSAME(jobvr, 'V')

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * N
    IF (.NOT. (LSAME(sense, 'N') .OR. LSAME(sense, 'E'))) THEN
      lwmin = MAX(lwmin, N * N + 2 * N)
    END IF
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -25
    RETURN
  END IF

  CALL CGEEVX(balanc, 'V', 'V', sense, N, A, LDA, W, VL, LDVL, VR, LDVR, &
              ILO, IHI, SCALE, ABNRM, RCONDE, RCONDV, WORK, LWORK, RWORK, INFO)

  IF (INFO /= 0) RETURN

  ALLOCATE(dA_vr(N, N), dAh_vl(N, N), uv_vec(N))

  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vld(j, i) = CZERO
      vrd(j, i) = CZERO
    END DO
  END DO

  CALL CGEMM('N', 'N', N, N, N, CONE, AD, LDA, VR, LDVR, CZERO, dA_vr, N)
  CALL CGEMM('C', 'N', N, N, N, CONE, AD, LDA, VL, LDVL, CZERO, dAh_vl, N)

  DO i = 1, N
    uv = CZERO
    DO k = 1, N
      uv = uv + CONJG(VL(k,i)) * VR(k,i)
    END DO
    uv_vec(i) = uv
    
    IF (ABS(uv) < DEF_TOL) THEN
      INFO = -200
      DEALLOCATE(dA_vr, dAh_vl, uv_vec)
      RETURN
    END IF
  END DO

  DO i = 1, N
    DO j = i+1, N
      diff = W(i) - W(j)
      IF (ABS(diff) < EIG_TOL) THEN
        INFO = -201
        DEALLOCATE(dA_vr, dAh_vl, uv_vec)
        RETURN
      END IF
    END DO
  END DO

  DO i = 1, N
    udav = CZERO
    DO k = 1, N
      udav = udav + CONJG(VL(k,i)) * dA_vr(k,i)
    END DO
    WD(i) = udav / uv_vec(i)
  END DO

  DO i = 1, N
    DO j = 1, N
      IF (j /= i) THEN
        diff = W(i) - W(j)
        
        numer = CZERO
        DO k = 1, N
          numer = numer + CONJG(VL(k,j)) * dA_vr(k,i)
        END DO
        
        coef = numer / (diff * uv_vec(j))
        
        DO k = 1, N
          vrd(k, i) = vrd(k, i) + coef * VR(k,j)
        END DO
      END IF
    END DO
  END DO

  ! Left eigenvector derivatives:
  ! du_i = Σ_{j≠i} [(v_j^H * dA^H * u_i) / (conj(λ_i - λ_j) * conj(u_j^H * v_j))] * u_j
  IF (compute_vl) THEN
    DO i = 1, N
      DO j = 1, N
        IF (j /= i) THEN
          diff = CONJG(W(i) - W(j))

          numer = CZERO
          DO k = 1, N
            numer = numer + CONJG(VR(k,j)) * dAh_vl(k,i)
          END DO

          coef = numer / (diff * CONJG(uv_vec(j)))

          DO k = 1, N
            vld(k, i) = vld(k, i) + coef * VL(k,j)
          END DO
        END IF
      END DO
    END DO
  END IF

  IF (.NOT. compute_vl) THEN
    DO j = 1, N
      DO i = 1, N
        vld(i, j) = CZERO
      END DO
    END DO
  END IF

  IF (.NOT. compute_vr) THEN
    DO j = 1, N
      DO i = 1, N
        vrd(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(dA_vr, dAh_vl, uv_vec)

END SUBROUTINE CGEEVX_D








