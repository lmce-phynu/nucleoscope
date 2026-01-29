set_directory_properties(PROPERTIES EXCLUDE_FROM_ALL 1)
# set_directory_properties(PROPERTIES CLEAN_NO_CUSTOM 1) #not working 
# Test with Add_ExternalProject ?

add_subdirectory(Catch2-devel)
add_subdirectory(rapidyaml-0.3.0)
