set(MPLUS_NATIVE_TESTS
  metric_config_regression disabled_metric_regression sampling_seed_regression
  ngf_kernel_derivative_regression mplus_transform_derivative_regression
  registration_core_regression ngf_adjoint_fast_regression sampler_regression
  optimizer_regression cuda_distance_regression cuda_bspline_regression cuda_mattes_regression cuda_ngf_regression cuda_support_regression hybrid_metric_regression mattes_v4_regression ngf_eta_regression
  bspline_init_regression regularization_regression transform_ops_regression consistency_regression symmetric_cost_regression)

foreach(test ${MPLUS_NATIVE_TESTS})
  add_executable(${test} ${test}.cxx)
  target_link_libraries(${test} PRIVATE Mplus::core)
  set_target_properties(${test} PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
  add_test(NAME ${test} COMMAND ${test})
endforeach()

# Core vs legacy CLI: identical options must give identical transforms.
add_executable(registration_core_cli_parity registration_core_cli_parity.cxx)
target_link_libraries(registration_core_cli_parity PRIVATE Mplus::core)
set_target_properties(registration_core_cli_parity PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME registration_core_cli_parity
         COMMAND registration_core_cli_parity $<TARGET_FILE:3DRegSimilarity> $<TARGET_FILE:3DRegBsplines>
                 ${CMAKE_CURRENT_BINARY_DIR}/parity)

# Installed package: find_package(Mplus) from a separate project.
add_test(NAME package_consumer
         COMMAND ${CMAKE_COMMAND} -DBUILD=${CMAKE_BINARY_DIR} -DWORK=${CMAKE_CURRENT_BINARY_DIR}/package_consumer
                 -DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}/package_consumer -DITK_DIR=${ITK_DIR}
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/package_consumer/verify.cmake)

# JSON schema and the simplified mplus CLI (register/apply parity with the core API).
add_executable(config_cli_regression config_cli_regression.cxx)
target_link_libraries(config_cli_regression PRIVATE Mplus::core)
set_target_properties(config_cli_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME config_cli_regression
         COMMAND config_cli_regression $<TARGET_FILE:mplus> ${CMAKE_CURRENT_BINARY_DIR}/config_cli)

add_executable(svf_regression svf_regression.cxx)
target_link_libraries(svf_regression PRIVATE mplus_core)
add_test(NAME svf_regression COMMAND svf_regression)
add_executable(svf_cost_regression svf_cost_regression.cxx)
target_link_libraries(svf_cost_regression PRIVATE mplus_core)
add_test(NAME svf_cost_regression COMMAND svf_cost_regression)

# Explicit fixed-parameter diagnostic; patient invocation is never a CTest.
add_executable(saved_objective_inspect saved_objective_inspect.cxx)
target_link_libraries(saved_objective_inspect PRIVATE Mplus::core)
set_target_properties(saved_objective_inspect PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
if(MPLUS_ENABLE_CUDA)
  add_test(NAME ngf_saved_precision_phantom COMMAND saved_objective_inspect)
endif()

add_executable(deformation_quality_regression deformation_quality_regression.cxx)
target_link_libraries(deformation_quality_regression PRIVATE Mplus::core)
set_target_properties(deformation_quality_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME deformation_quality_regression COMMAND deformation_quality_regression)
add_executable(cuda_regularization_regression cuda_regularization_regression.cxx)
target_link_libraries(cuda_regularization_regression PRIVATE Mplus::core)
set_target_properties(cuda_regularization_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME cuda_regularization_regression COMMAND cuda_regularization_regression)
add_executable(roi_quality_regression roi_quality_regression.cxx)
target_link_libraries(roi_quality_regression PRIVATE Mplus::core)
set_target_properties(roi_quality_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME roi_quality_regression COMMAND roi_quality_regression)

add_executable(debug_snapshot_regression debug_snapshot_regression.cxx)
target_link_libraries(debug_snapshot_regression PRIVATE Mplus::core)
set_target_properties(debug_snapshot_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME debug_snapshot_regression COMMAND debug_snapshot_regression ${CMAKE_CURRENT_BINARY_DIR}/debug_snapshots)
add_executable(physical_metric_regression physical_metric_regression.cxx)
target_link_libraries(physical_metric_regression PRIVATE Mplus::core)
set_target_properties(physical_metric_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME physical_metric_regression COMMAND physical_metric_regression)
add_executable(physical_combined_regression physical_combined_regression.cxx)
target_link_libraries(physical_combined_regression PRIVATE Mplus::core)
set_target_properties(physical_combined_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME physical_combined_regression COMMAND physical_combined_regression)
add_executable(image_channels_regression image_channels_regression.cxx)
target_link_libraries(image_channels_regression PRIVATE Mplus::core)
set_target_properties(image_channels_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME image_channels_regression COMMAND image_channels_regression)
add_executable(calibration_regression calibration_regression.cxx)
target_link_libraries(calibration_regression PRIVATE Mplus::core)
set_target_properties(calibration_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME calibration_regression COMMAND calibration_regression)
add_executable(image_channels_cuda_regression image_channels_cuda_regression.cxx)
target_link_libraries(image_channels_cuda_regression PRIVATE Mplus::core)
set_target_properties(image_channels_cuda_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME image_channels_cuda_regression COMMAND image_channels_cuda_regression)
add_executable(corrective_metric_regression corrective_metric_regression.cxx)
target_link_libraries(corrective_metric_regression PRIVATE Mplus::core)
set_target_properties(corrective_metric_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME corrective_metric_regression COMMAND corrective_metric_regression)
add_executable(composition_config_regression composition_config_regression.cxx)
target_link_libraries(composition_config_regression PRIVATE Mplus::core)
set_target_properties(composition_config_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME composition_config_regression COMMAND composition_config_regression)
add_executable(balancing_regression balancing_regression.cxx)
target_link_libraries(balancing_regression PRIVATE Mplus::core)
set_target_properties(balancing_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME balancing_regression COMMAND balancing_regression)
add_executable(optimizer_interop_regression optimizer_interop_regression.cxx)
target_link_libraries(optimizer_interop_regression PRIVATE Mplus::core)
set_target_properties(optimizer_interop_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME optimizer_interop_regression COMMAND optimizer_interop_regression)
add_executable(metric_objective_audit metric_objective_audit.cxx)
target_link_libraries(metric_objective_audit PRIVATE Mplus::core)
set_target_properties(metric_objective_audit PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME metric_objective_audit COMMAND metric_objective_audit)
add_executable(balancing_cuda_regression balancing_cuda_regression.cxx)
target_link_libraries(balancing_cuda_regression PRIVATE Mplus::core)
set_target_properties(balancing_cuda_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME balancing_cuda_regression COMMAND balancing_cuda_regression)

add_test(NAME balanced_svf_cost_regression COMMAND svf_cost_regression --balancing)

add_executable(offline_history_regression offline_history_regression.cxx)
target_link_libraries(offline_history_regression PRIVATE Mplus::core)
set_target_properties(offline_history_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME offline_history_regression COMMAND offline_history_regression ${CMAKE_CURRENT_BINARY_DIR}/offline_history)

add_executable(sparse_label_regression sparse_label_regression.cxx)
target_link_libraries(sparse_label_regression PRIVATE Mplus::core)
set_target_properties(sparse_label_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME sparse_label_regression COMMAND sparse_label_regression)

add_executable(anatomical_sampling_regression anatomical_sampling_regression.cxx)
target_link_libraries(anatomical_sampling_regression PRIVATE Mplus::core)
set_target_properties(anatomical_sampling_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME anatomical_sampling_regression COMMAND anatomical_sampling_regression)

add_executable(convergence_regression convergence_regression.cxx)
target_link_libraries(convergence_regression PRIVATE Mplus::core)
set_target_properties(convergence_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME convergence_regression COMMAND convergence_regression)

add_executable(anatomical_initialization_regression anatomical_initialization_regression.cxx)
target_link_libraries(anatomical_initialization_regression PRIVATE Mplus::core)
set_target_properties(anatomical_initialization_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME anatomical_initialization_regression COMMAND anatomical_initialization_regression)

add_executable(anatomical_safeguards_regression anatomical_safeguards_regression.cxx)
target_link_libraries(anatomical_safeguards_regression PRIVATE Mplus::core)
set_target_properties(anatomical_safeguards_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME anatomical_safeguards_regression COMMAND anatomical_safeguards_regression)

add_executable(paired_checkpoint_regression paired_checkpoint_regression.cxx)
target_link_libraries(paired_checkpoint_regression PRIVATE Mplus::core)
set_target_properties(paired_checkpoint_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME paired_checkpoint_regression COMMAND paired_checkpoint_regression)

foreach(test linear_sequence_regression extended_optimizer_regression)
  add_executable(${test} ${test}.cxx)
  target_link_libraries(${test} PRIVATE Mplus::core)
  set_target_properties(${test} PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
  add_test(NAME ${test} COMMAND ${test})
endforeach()

add_executable(audit_fixes_regression audit_fixes_regression.cxx)
target_link_libraries(audit_fixes_regression PRIVATE Mplus::core)
set_target_properties(audit_fixes_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME audit_fixes_regression COMMAND audit_fixes_regression)

add_executable(soft_dice_folding_regression soft_dice_folding_regression.cxx)
target_link_libraries(soft_dice_folding_regression PRIVATE Mplus::core)
set_target_properties(soft_dice_folding_regression PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
add_test(NAME soft_dice_folding_regression COMMAND soft_dice_folding_regression)

foreach(test roi_surface_fit_regression roi_surface_stage_regression)
  add_executable(${test} ${test}.cxx)
  target_link_libraries(${test} PRIVATE Mplus::core)
  set_target_properties(${test} PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/tests)
  add_test(NAME ${test} COMMAND ${test})
endforeach()
