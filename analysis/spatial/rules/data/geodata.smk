rule download_and_unpack_geodata:
	output:
		naturalearth = "geodata/naturalearthdata.Rdata",
		piel         = "geodata/2013_Sickle_Haemoglobin_HbS_Allele_Freq_Global_5k_Decompressed.tif",
		pfpr         = "geodata/2024_GBD2023_Global_PfPR_2000.tif"
	shell: """
	mkdir -p geodata
	cd geodata
	curl -O https::bandgroup.org/resource/12/data/geodata.zip
	unzip geodata.zip
	rm geodata.zip
"""
