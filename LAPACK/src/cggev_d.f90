!  CGGEV_D: Forward-mode differentiated CGGEV (generalized complex non-symmetric)
!
!  Formula: dλ_i = l_i^H (dA - λ_i dB) r_i / (l_i^H B r_i)
!
!  CGGEV returns complex ALPHA and BETA, so λ = ALPHA/BETA.
!  On exit: ALPHAD stores dλ, BETAD = 0.
!
!  =====================================================================
SUBROUTINE CGGEV_D(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                   alpha, alphad, beta, betad, &
                   vl, vld, ldvl, vr, vrd, ldvr, &
                   work, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(lda, *), bd(ldb, *)
  COMPLEX, INTENT(OUT) :: alpha(*), alphad(*), beta(*), betad(*)
  COMPLEX, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  COMPLEX, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  COMPLEX, INTENT(INOUT) :: work(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0), CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: DEF_TOL = 1.0E-6

  INTEGER :: i, j, k, lwmin, info_ev
  COMPLEX :: lam, lb, ldab, t
  COMPLEX, ALLOCATABLE :: bsave(:,:), dA_vr(:,:), dB_vr(:,:), B_vr(:,:)

  LOGICAL :: LSAME
  EXTERNAL :: CGGEV, CGEMM, LSAME

  info = 0
  IF (n <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * n
  END IF

  IF (lwork == -1) THEN
    work(1) = CMPLX(REAL(lwmin), 0.0E0)
    RETURN
  END IF

  IF (n == 0) RETURN

  ALLOCATE(bsave(n, n))
  DO j = 1, n
    DO k = 1, n
      bsave(k, j) = b(k, j)
    END DO
  END DO

  CALL CGGEV('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, lwork, rwork, info_ev)
  IF (info_ev /= 0) THEN
    info = info_ev
    DEALLOCATE(bsave)
    RETURN
  END IF

  DO i = 1, n
    alphad(i) = CZERO
    betad(i) = CZERO
    DO k = 1, n
      vld(k, i) = CZERO
      vrd(k, i) = CZERO
    END DO
  END DO

  ALLOCATE(dA_vr(n, n), dB_vr(n, n), B_vr(n, n))
  CALL CGEMM('N', 'N', n, n, n, CONE, ad, lda, vr, ldvr, CZERO, dA_vr, n)
  CALL CGEMM('N', 'N', n, n, n, CONE, bd, ldb, vr, ldvr, CZERO, dB_vr, n)
  CALL CGEMM('N', 'N', n, n, n, CONE, bsave, n, vr, ldvr, CZERO, B_vr, n)

  DO i = 1, n
    IF (ABS(beta(i)) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
      RETURN
    END IF
    lam = alpha(i) / beta(i)

    lb = CZERO
    DO k = 1, n
      lb = lb + CONJG(vl(k,i)) * B_vr(k,i)
    END DO
    IF (ABS(lb) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
      RETURN
    END IF

    ldab = CZERO
    DO k = 1, n
      t = dA_vr(k,i) - lam * dB_vr(k,i)
      ldab = ldab + CONJG(vl(k,i)) * t
    END DO

    alphad(i) = ldab / lb
    betad(i) = CZERO
  END DO

  DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)

END SUBROUTINE CGGEV_D
