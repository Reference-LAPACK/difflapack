!  ZGGEV_B: Reverse-mode differentiated ZGGEV (generalized complex non-symmetric)
!
!  Formula:
!    Ā = VL * G_bar * VR^H
!    B̄ = -VL * diag(conj(λ)) * G_bar * VR^H
!
!  where G_bar(i,i) = alphad(i) / conj(s_i), s_i = l_i^H B r_i
!
!  =====================================================================
SUBROUTINE ZGGEV_B(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                   alpha, alphad, beta, betad, &
                   vl, vld, ldvl, vr, vrd, ldvr, &
                   work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *), bd(ldb, *)
  COMPLEX*16, INTENT(OUT) :: alpha(*), beta(*)
  COMPLEX*16, INTENT(IN) :: alphad(*), betad(*)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, *), vr(ldvr, *)
  COMPLEX*16, INTENT(IN) :: vld(ldvl, *), vrd(ldvr, *)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0), CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  INTEGER :: i, j, k, info_ev
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX*16 :: uv

  COMPLEX*16, ALLOCATABLE :: bsave(:,:), ac(:,:), bc(:,:)
  COMPLEX*16, ALLOCATABLE :: wc(:), B_vr(:,:)
  COMPLEX*16, ALLOCATABLE :: G_bar(:,:), temp(:,:), temp2(:,:)
  COMPLEX*16, ALLOCATABLE :: R_mat(:,:), L_mat(:,:), s_vec(:)

  EXTERNAL :: ZGGEV, LSAME, ZGEMM

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  IF (n <= 0) THEN
    IF (lwork == -1) work(1) = DCMPLX(1.0D0, 0.0D0)
    RETURN
  END IF

  IF (lwork == -1) THEN
    work(1) = DCMPLX(DBLE(2*n), 0.0D0)
    RETURN
  END IF

  ALLOCATE(bsave(n, n), ac(n, n), bc(n, n))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
      bc(i, j) = b(i, j)
      bsave(i, j) = b(i, j)
    END DO
  END DO

  CALL ZGGEV('V', 'V', n, ac, n, bc, n, alpha, beta, &
             vl, n, vr, n, work, lwork, rwork, info_ev)
  IF (info_ev /= 0) THEN
    info = info_ev
    DEALLOCATE(bsave, ac, bc)
    RETURN
  END IF

  ALLOCATE(wc(n), B_vr(n, n))
  ALLOCATE(G_bar(n, n), temp(n, n), temp2(n, n))
  ALLOCATE(R_mat(n, n), L_mat(n, n), s_vec(n))

  ! Compute eigenvalues and B*VR
  CALL ZGEMM('N', 'N', n, n, n, CONE, bsave, n, vr, n, CZERO, B_vr, n)

  DO i = 1, n
    IF (ABS(beta(i)) < DEF_TOL) THEN
      info = -100
      GOTO 999
    END IF
    wc(i) = alpha(i) / beta(i)
  END DO

  ! Biorthogonal norms s_i = l_i^H B r_i
  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + CONJG(vl(i, k)) * B_vr(i, k)
    END DO
    s_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      GOTO 999
    END IF
  END DO

  ! Compute R = VR^H * vrd and L = VL^H * vld
  IF (use_vr) THEN
    CALL ZGEMM('C', 'N', n, n, n, CONE, vr, n, vrd, n, CZERO, R_mat, n)
  ELSE
    R_mat = CZERO
  END IF

  IF (use_vl) THEN
    CALL ZGEMM('C', 'N', n, n, n, CONE, vl, n, vld, n, CZERO, L_mat, n)
  ELSE
    L_mat = CZERO
  END IF

  ! Build G_bar
  DO i = 1, n
    G_bar(i, i) = alphad(i) / CONJG(s_vec(i))
    DO j = 1, n
      IF (j /= i) THEN
        G_bar(j, i) = (R_mat(j, i) / CONJG(s_vec(j)) &
                     - CONJG(L_mat(i, j)) / CONJG(s_vec(i))) &
                     / CONJG(wc(i) - wc(j))
      END IF
    END DO
  END DO

  ! Ā = VL * G_bar * VR^H
  CALL ZGEMM('N', 'N', n, n, n, CONE, vl, n, G_bar, n, CZERO, temp, n)
  CALL ZGEMM('N', 'C', n, n, n, CONE, temp, n, vr, n, CZERO, ad, lda)

  ! B̄ = -VL * diag(conj(λ)) * G_bar * VR^H
  DO j = 1, n
    DO i = 1, n
      temp(i, j) = CONJG(wc(i)) * G_bar(i, j)
    END DO
  END DO
  CALL ZGEMM('N', 'N', n, n, n, CONE, vl, n, temp, n, CZERO, temp2, n)
  CALL ZGEMM('N', 'C', n, n, n, CONE, temp2, n, vr, n, CZERO, bd, ldb)
  DO j = 1, n
    DO i = 1, n
      bd(i, j) = -bd(i, j)
    END DO
  END DO

999 CONTINUE
  DEALLOCATE(bsave, ac, bc, wc, B_vr, G_bar, temp, temp2, R_mat, L_mat, s_vec)

END SUBROUTINE ZGGEV_B
