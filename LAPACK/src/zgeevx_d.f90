!  ZGEEVX_D: Forward-mode differentiated ZGEEVX (expert version of ZGEEV)
!
!  Uses the same perturbation theory formula as ZGEEV for derivatives.
!
!  =====================================================================
SUBROUTINE ZGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, &
                    vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, &
                    rconde, rcondv, work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE
  ! Left and right eigenvector derivatives via Giles (2008), Sec. 6.

  ! Arguments
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  DOUBLE PRECISION, INTENT(OUT) :: abnrm
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  COMPLEX*16, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  DOUBLE PRECISION, INTENT(OUT) :: scale(*), rconde(*), rcondv(*)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)

  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  ! Local
  INTEGER :: i, j, k, lwmin
  COMPLEX*16 :: uv, udav, diff, numer, coef
  LOGICAL :: compute_vl, compute_vr
  COMPLEX*16, ALLOCATABLE :: dA_vr(:,:), dAh_vl(:,:), uv_vec(:)

  LOGICAL :: LSAME
  EXTERNAL :: ZGEEVX, LSAME, ZGEMM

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

  CALL ZGEEVX(balanc, 'V', 'V', sense, N, A, LDA, W, VL, LDVL, VR, LDVR, &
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

  CALL ZGEMM('N', 'N', N, N, N, CONE, AD, LDA, VR, LDVR, CZERO, dA_vr, N)
  CALL ZGEMM('C', 'N', N, N, N, CONE, AD, LDA, VL, LDVL, CZERO, dAh_vl, N)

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

END SUBROUTINE ZGEEVX_D








