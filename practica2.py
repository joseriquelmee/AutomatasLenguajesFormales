import ssl

import regex as re
import urllib.request


# encoding:utf-8

def tabla_conversion(diana):
    if diana.group(1) is not None:  # R
        return "[AG]"  # A o G
    if diana.group(2) is not None:  # Y
        return "[CT]"  # C o T
    if diana.group(3) is not None:  # M
        return "[AC]"  # A o C
    if diana.group(4) is not None:  # K
        return "[GT]"  # G o T
    if diana.group(5) is not None:  # S
        return "[CG]"  # C o G
    if diana.group(6) is not None:  # W
        return "[AT]"  # A o T
    if diana.group(7) is not None:  # B
        return "[CGT]"  # C o G o T
    if diana.group(8) is not None:  # D
        return "[AGT]"  # A o G o T
    if diana.group(9) is not None:  # H
        return "[ACT]"  # A o C o T
    if diana.group(10) is not None:  # V
        return "[ACG]"  # A o C o G
    if diana.group(11) is not None:  # N
        return "[ACGT]"  # A o C o G o T


def insertar_enzima(dic_enzimas):
    modelo_enzima = r'\p{Lu}[a-z].+[A-Z](=? )'
    er_enzima = re.compile(modelo_enzima)
    modelo_diana = r'(?<= )[\p{L}\^]+$'
    er_diana = re.compile(modelo_diana)
    modelo_casita = r'\^'
    er_casita = re.compile(modelo_casita)
    modelo_codigoExtendido = r'([R])|([Y])|([M])|([K])|([S])|([W])|([B])|([D])|([H])|([V])|([N])'
    er_codigoExtendido = re.compile(modelo_codigoExtendido)



    try:
        url = 'https://aulavirtual.um.es/access/content/group/1896_G_2022_N_N/PRACTICAS/PRACTICA%202/link_bionet.txt'
        context = ssl.create_default_context()
        context.set_ciphers("DEFAULT")
        link = urllib.request.urlopen(url, context=context)
        print('Cargando link_bionet.txt...')
        for indice, lin in enumerate(link.readlines(), 0):
            lin = lin.decode().strip()
            if indice >= 10:
                pos_enzima = er_enzima.search(lin.rstrip())
                pos_diana = er_diana.search(lin.rstrip())
                posicion_casita = 0

                if pos_enzima and pos_diana:
                    enzima = lin[pos_enzima.start():pos_enzima.end()]
                    diana = lin[pos_diana.start():pos_diana.end()]

                    # buscar posicion de ^ en la diana
                    for m in re.finditer(er_casita, diana):
                        posicion_casita = m.start()

                    # eliminar ^
                    diana_sin = er_casita.sub('', diana)

                    # transformar según la tabla

                    transformar = re.sub(er_codigoExtendido, tabla_conversion, diana_sin)
                    # guardar en diccionario
                    if not dic_enzimas.get(enzima):
                        dic_enzimas[enzima] = {}
                        dic_enzimas[enzima]['ER'] = transformar
                        dic_enzimas[enzima]['posicion'] = [posicion_casita]
                    else:
                        dic_enzimas[enzima]['ER'] = '(' + dic_enzimas[enzima]['ER'] + ') | (' + transformar + ')'
                        dic_enzimas[enzima]['posicion'].append(posicion_casita)


    except IOError as e:
        print('link_bionet no disponible: ', e)

    return dic_enzimas


def mapa_dianas(diccionario_gen):
    # ER gen
    modelo_gen = r'(?<=\>)\p{Lu}\.\w+'
    er_gen = re.compile(modelo_gen)
    # ER espacios
    modelo_espacios = r'[\s|\n]'
    er_espacios = re.compile(modelo_espacios)
    # ER nucleótidos
    modelo_nucl = r'\d+(?=\s)'
    er_nucl = re.compile(modelo_nucl)
    # ER cadenaADN
    modelo_adn = r'^\w.+'
    er_adn = re.compile(modelo_adn)
    cadena_completa = ''

    try:
        url = 'https://aulavirtual.um.es/access/content/group/1896_G_2022_N_N/PRACTICAS/PRACTICA%202/All_C_genes_DNA.txt'
        context = ssl.create_default_context()
        context.set_ciphers("DEFAULT")
        link = urllib.request.urlopen(url, context=context)
        print('Cargando All_C_genes_DNA.txt ...')
        for linea in link.readlines():
            linea = linea.decode().strip()
            match_gen = er_gen.search(linea.rstrip())
            match_nucl = er_nucl.search(linea.rstrip())
            match_adn = er_adn.search(linea.rstrip())

            if match_gen:
                gen = linea[match_gen.start():match_gen.end()]
                # crea una nueva entrada en el diccionario si no existía ya y guarda la información
                if not diccionario_gen.get(gen):
                    diccionario_gen[gen] = {}
                    diccionario_gen[gen]['nucleotidos'] = linea[match_nucl.start():match_nucl.end()]
                    cadena_completa = ''

            if match_adn:
                # añade la cadena en su respectiva entrada del diccionario
                adn = linea[match_adn.start():match_adn.end()]
                cadena_completa = cadena_completa + er_espacios.sub('', adn)
                diccionario_gen[gen]['adn'] = cadena_completa

    except IOError as e:
        print('link_bionet no disponible: ', e)

    return diccionario_gen


def buscar_gen(diccionario_gen_ej, ej_gen):
    if diccionario_gen_ej.get(ej_gen):
        print('-------------- ' + diccionario_gen_ej[ej_gen]['nucleotidos'] + ' nucleotidos')
        x = diccionario_gen_ej[ej_gen]['adn']
        print(x)
        return x
    else:
        print('No se ha encontrado el gen')


def buscar_enzima(enzima, cadena, diccionario_enzimas):
    posicion = []
    aux = []
    er_entrada = re.compile(enzima)

    for clave in diccionario_enzimas:
        if er_entrada.fullmatch(clave):
            er = diccionario_enzimas[clave]['ER']

            for i in re.finditer(er, cadena):
                pos = diccionario_enzimas[clave]['posicion'][0] + i.start()
                posicion.append(pos)
                aux.append(pos)

            if not len(posicion) == 0:
                print(clave + ' #', str(posicion))


        posicion = []

    if len(aux) == 0:
        print("Nombre de enzima incorrecto")
        
    print('--------------')


if __name__ == '__main__':
    diccionario_enzimas = {}
    diccionario_gen = {}
    print('==============')
    insertar_enzima(diccionario_enzimas)
    mapa_dianas(diccionario_gen)
    print('--------------')
    gen = input('Gen >> ')
    while gen != '':
        cad = buscar_gen(diccionario_gen, gen)
        print('--------------')
        e_enzima = input('Enzima >> ')
        while e_enzima != '':
            buscar_enzima(e_enzima, cad, diccionario_enzimas)
            e_enzima = input('Enzima >> ')

        print('--------------')
        gen = input('Gen >> ')

    print('==============')