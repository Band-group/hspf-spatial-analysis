rule download_and_unpack_geodata:
	output:
		naturalearth = "geodata/naturalearthdata.Rdata",
		piel         = "geodata/2013_Sickle_Haemoglobin_HbS_Allele_Freq_Global_5k_Decompressed.tif",
		pfpr         = "geodata/2024_GBD2023_Global_PfPR_2000.tif",
		geodata      = directory( "geodata" )
	params:
		url = "https://bandgroup.org/resource/12/data/geodata.zip"
	shell: """
	mkdir -p geodata
	cd geodata
	curl -o geodata.zip {params.url}
	unzip geodata.zip
	rm geodata.zip
"""
