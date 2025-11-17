# AidaAbraldesOtero_Trabajo2.R
# Trabajo final Bioinformática - Curso 25/26
# Análisis de parámetros biomédicos por tratamiento

# 1. Cargar librerías (si necesarias) y datos del archivo "datos_biomed.csv". (0.5 pts)

# 1. Establecer el directorio de trabajo al Escritorio del usuario actual
setwd(file.path(Sys.getenv("HOME"), "Desktop"))

# 2. Cargar el archivo CSV
datos <- read.csv("datos_biomed.csv",
                  header = TRUE,
                  sep = ",",
                  stringsAsFactors = FALSE)

# 3. Verificar que se cargó correctamente
head(datos)

# (Opcional) Ver la estructura del dataset
str(datos)

# Explicación del Paso 1: En este paso cargamos las librerías necesarias para los análisis posteriores, en este caso ggplot2 para gráficos y tidyr para manipulación de datos. Luego, leemos los datos desde un archivo CSV ubicado en el escritorio usando read.csv(), especificando que la primera fila contiene los nombres de las columnas (header = TRUE) y que el separadores la coma. Finalmente, verificamos que los datos se han cargado correctamente con head() para ver las primeras filas y str() para examinar la estructura y tipos de las columnas.


# 2. Exploración inicial con las funciones head(), summary(), dim() y str(). ¿Cuántas variables hay? ¿Cuántos tratamientos? (0.5 pts)


# 1. Ver las primeras filas del dataset
head(datos)

# 2. Resumen estadístico básico de todas las variables
summary(datos)

# 3. Ver las dimensiones del dataset: filas y columnas
dim(datos)   # filas = observaciones, columnas = variables

# 4. Ver la estructura interna (tipos de datos, ejemplos de valores)
str(datos)

# 5. Número de variables (columnas)
num_variables <- ncol(datos)
cat("Número de variables:", num_variables, "\n")

# 6. Número de tratamientos (asumiendo que la columna se llama 'tratamiento')
if("tratamiento" %in% colnames(datos)){
  num_tratamientos <- length(unique(datos$tratamiento))
  cat("Número de tratamientos distintos:", num_tratamientos, "\n")
} else {
  cat("No se encontró una columna llamada 'tratamiento'\n")
}


# Explicación del Paso 2: En este paso realizamos una exploración inicial de los datos utilizando funciones de Rbase. head() permite ver las primeras filas del data frame, summary() proporciona un resumen estadístico de cada variable, dim() muestra el número de filas y columnas, y str() muestra la estructura de los datos y el tipo de cada columna. Además, calculamos el número total de variables con ncol() y el número de tratamientos distintos con length(unique()). Esta exploración inicial es fundamental para entender la composición de los datos antes de realizar análisis estadísticos o gráficos.




# 3. Una gráfica que incluya todos los boxplots por tratamiento. (1 pt)


# Variables numéricas
variables <- c("Glucosa", "Presion", "Colesterol")
n <- length(variables)

# Configurar la ventana gráfica: 1 fila, n columnas
par(mfrow=c(1, n), mar=c(5,4,2,1))

# Colores suaves para cada variable
colores <- c("lightblue", "lightgreen", "lightpink")

# Crear un boxplot por cada variable
for(i in 1:n){
  var <- variables[i]
  boxplot(datos[[var]] ~ datos$Tratamiento,
          main = var,
          xlab = "Tratamiento",
          ylab = var,
          col = colores[i],   # color de la caja
          border = "black",   # borde negro para que se vea claramente
          notch = FALSE)      # sin muescas, para un boxplot clásico
}

# Restaurar la ventana gráfica a 1 gráfico por defecto
par(mfrow=c(1,1))

# Explicación del Paso 3:En este paso generamos boxplots para las variables Glucosa, Presion y Colesterol por tratamiento utilizando R base. La función boxplot() permite visualizar la mediana, los cuartiles y los posibles valores atípicos de cada grupo. Se utiliza un bucle for paracrear un boxplot por cada variable, y se configura la ventana gráfica con par(mfrow)para que todos los gráficos aparezcan en una sola fila, facilitando la comparación. Cada boxplot tiene un color de relleno claro y borde negro para mejorar la claridad visual.




# 4. Realiza un violin plot (investiga qué es). (1 pt)

# Instalar ggplot2 y tidyr 
if(!require(ggplot2)) install.packages("ggplot2", dependencies = TRUE)
if(!require(tidyr)) install.packages("tidyr", dependencies = TRUE)

# Cargar librerías
library(ggplot2)
library(tidyr)

# Convertir los datos a formato largo (necesario para ggplot2)
datos_largos <- pivot_longer(
  cbind(Tratamiento = datos$Tratamiento, datos[, c("Glucosa","Presion","Colesterol")]),
  cols = -Tratamiento,
  names_to = "Variable",
  values_to = "Valor"
)

# Crear violin plot
ggplot(datos_largos, aes(x = Tratamiento, y = Valor, fill = Tratamiento)) +
  geom_violin(trim = FALSE, color = "black") +   # trim=FALSE mantiene extremos de los datos
  geom_boxplot(width = 0.1, fill = "white", outlier.color = "red") +  # boxplot interno
  facet_wrap(~Variable, scales = "free_y") +     # un panel por variable
  labs(title = "Violin plots por Tratamiento",
       x = "Tratamiento",
       y = "Valor") +
  theme_minimal() +
  theme(legend.position = "none")  # quitar leyenda porque el color ya indica tratamiento

# Explicación del Paso 4:.En este paso creamos violin plots para las variables Glucosa, Presion y Colesterol por tratamiento utilizando ggplot2. Un violin plot en R se utliza para visualizar la distribución y la desnidad de una variable numérica permitiendo compararla entre diferentes grupos.Primero, transformamos los datos a formato largo con pivot_longer() de tidyr, porque ggplot2 necesita que cada fila represente un valor y sucategoría correspondiente. Luego, geom_violin() dibuja un violin plot real para cada tratamiento, mostrando la densidad de los datos a lo largo del eje y. Se añade un geom_boxplot() interno para mostrar mediana y cuartiles, con outliers en rojo para identificar valores extremos. Con facet_wrap(~Variable) creamos un panel por cada variable permitiendo comparar visualmente la distribución de cada variable entre tratamientos. Se aplica theme_minimal() para un diseño limpio y se quita la leyenda porque el color ya identifica cada tratamiento. Esta representación es muy útil para observar la forma, dispersión y diferencias entre grupos de manera clara y profesional.




# 5. Realiza un gráfico de dispersión "Glucosa vs Presión". Emplea legend() para incluir una leyenda en la parte inferior derecha. (1 pt)

# Extraer tratamientos únicos
tratamientos <- unique(datos$Tratamiento)

# Colores para cada tratamiento
col_trat <- c("red", "blue", "green", "orange", "purple")
col_trat <- rep(col_trat, length.out=length(tratamientos))

# Crear gráfico vacío
plot(datos$Glucosa, datos$Presion,
     type = "n",  # tipo "n" para crear el lienzo sin dibujar puntos
     xlab = "Glucosa",
     ylab = "Presion",
     main = "Dispersión Glucosa vs Presion")

# Dibujar los puntos por tratamiento
for(i in 1:length(tratamientos)){
  grupo <- datos[datos$Tratamiento == tratamientos[i], ]
  points(grupo$Glucosa, grupo$Presion, col = col_trat[i], pch = 16)
}

# Añadir leyenda en la esquina inferior derecha
legend("bottomright", legend = tratamientos, col = col_trat[1:length(tratamientos)],
       pch = 16, title = "Tratamiento")

# Explicación del Paso 5: En este paso generamos un facet grid para visualizar la relación entre Colesterol y Presionseparada por cada tratamiento. Utilizamos ggplot2 y facet_wrap(~Tratamiento) para crear un panel por tratamiento, lo que permite comparar fácilmente la distribución de los datos entre los grupos. Los puntos se colorean según el tratamiento, y se aplica un tema "minimal" para un gráfico limpio. Se elimina la leyenda porque cada panel ya representa un tratamiento.


# 6. Realiza un facet Grid (investiga qué es): Colesterol vs Presión por tratamiento. (1 pt)

# Instalar ggplot2 
if(!require(ggplot2)) install.packages("ggplot2", repos = "https://cloud.r-project.org")
library(ggplot2)

# Crear gráfico con facet grid
ggplot(datos, aes(x = Colesterol, y = Presion)) +
  geom_point(aes(color = Tratamiento), size = 2) +  # puntos coloreados por tratamiento
  facet_wrap(~Tratamiento) +                        # un panel por tratamiento
  labs(title = "Colesterol vs Presion por Tratamiento",
       x = "Colesterol",
       y = "Presion") +
  theme_minimal() +
  theme(legend.position = "none")                   # quitamos la leyenda porque cada panel es un tratamiento

# Explicación del Paso 6: En este paso generamos un facet grid para visualizar la relación entre Colesterol y Presion separada por cada tratamiento.Un facet grid es un conjunto de gráficos distribuidos en paneles según una variable categórica, lo que permite comparar la misma relación entre diferentes grupos. Utilizamos ggplot2 y facet_wrap(~Tratamiento) para crear un panel por tratamiento, lo que permite comparar fácilmente la distribución de los datos entre los grupos. Los puntos se colorean según el tratamiento, y se aplica un tema minimal para un gráfico limpio. Se elimina la leyenda porque cada panel ya representa un tratamiento.



# 7. Realiza un histogramas para cada variable. (0.5 pts)

# Variables numéricas
variables <- c("Glucosa", "Presion", "Colesterol")
n <- length(variables)

# Configurar ventana gráfica: 1 fila, tantas columnas como variables
par(mfrow=c(1, n), mar=c(4,4,2,1))

# Loop por cada variable
for(var in variables){
  hist(datos[[var]],
       main = paste("Histograma de", var),
       xlab = var,
       col = "lightblue",
       border = "black")
}

# Restaurar ventana gráfica a 1 gráfico
par(mfrow=c(1,1))

# Explicación del Paso 7: En este paso creamos histogramas para cada variable numérica (Glucosa, Presion y Colesterol)usando la función hist() de R base. Configuramos la ventana gráfica con par(mfrow) para colocar todos los histogramas en una sola fila, lo que facilita la comparación visual.Cada histograma tiene un color de relleno claro y borde negro para que se vea claramente  la distribución de los datos. Al final, restauramos la ventana gráfica a la configuración por defecto.


# 8. Crea un factor a partir del tratamiento. Investifa factor(). (1 pt)

# Convertir la columna "Tratamiento" a factor
datos$TratamientoFactor <- factor(datos$Tratamiento)

# Mostrar la clase de la nueva columna
print(class(datos$TratamientoFactor))  # debe mostrar "factor"

# Mostrar los niveles del factor
print(levels(datos$TratamientoFactor))  # muestra los diferentes tratamientos

# Explicación del Paso 8:En este paso convertimos la columna Tratamiento en un factor utilizando la función factor(). Esto permite que R reconozca que se trata de una variable categórica y no numérica, lo que es útil para análisis estadísticos y gráficos. La nueva columna TratamientoFactor almacena esta información, y con class() verificamos que el tipo sea factor, mientras que levels() muestra los distintos niveles presentes en los datos,es decir, los diferentes tratamientos.



# 9. Obtén la media y desviación estándar de los niveles de glucosa por tratamiento. Emplea aggregate() o apply(). (0.5 pts)

# Usando aggregate para calcular media
media_glucosa <- aggregate(Glucosa ~ Tratamiento, data = datos, FUN = mean)
print("Media de Glucosa por Tratamiento:")
print(media_glucosa)

# Usando aggregate para calcular desviación estándar
sd_glucosa <- aggregate(Glucosa ~ Tratamiento, data = datos, FUN = sd)
print("Desviación estándar de Glucosa por Tratamiento:")
print(sd_glucosa)

# Explicación del Paso 9: En este paso calculamos la media y la desviación estándar de los niveles de Glucosa para cada tratamiento utilizando la función aggregate(). Esta función permite agruparlos datos según la columna Tratamiento y aplicar una función estadística sobre otravariable, en este caso Glucosa. Primero calculamos la media para observar el valor promedio por tratamiento, y luego la desviación estándar para evaluar la variabilidad dentro de cada grupo. Esto nos proporciona un resumen estadístico básico pero esencial para comparar los tratamientos.



# 10. Extrae los datos para cada tratamiento y almacenalos en una variable. Ejemplo todos los datos de Placebo en una variable llamada placebo. (1 pt)

# Suponiendo que tus tratamientos son "Placebo", "Tratamiento1", "Tratamiento2"
# Ajusta los nombres según tus datos reales
placebo <- subset(datos, Tratamiento == "Placebo")
tratamiento1 <- subset(datos, Tratamiento == "Tratamiento1")
tratamiento2 <- subset(datos, Tratamiento == "Tratamiento2")

# Verificar que se extrajeron correctamente
print("Datos de Placebo:")
print(head(placebo))

print("Datos de Tratamiento1:")
print(head(tratamiento1))

print("Datos de Tratamiento2:")
print(head(tratamiento2))

# Explicación del Paso 10: En este paso extraemos los datos correspondientes a cada tratamiento y los almacenamos en variables separadas: placebo, tratamiento1 y tratamiento2. Para ello usamos la función subset(), que permite seleccionar todas las filas del data frame donde la columna Tratamiento coincide con el valor deseado. Esto facilita realizar análisis específicos o comparaciones por tratamiento sin afectar el data frame original.


# 11. Evalúa si los datos siguen una distribución normal y realiza una comparativa de medias acorde. (1 pt)

# Suponiendo que quieres evaluar "Glucosa" por tratamiento
# Extraemos los datos por tratamiento
tratamientos <- unique(datos$Tratamiento)
glucosa_list <- lapply(tratamientos, function(t) datos$Glucosa[datos$Tratamiento == t])
names(glucosa_list) <- tratamientos

# 1. Test de normalidad: Shapiro-Wilk para cada grupo
cat("Test de normalidad (Shapiro-Wilk) por tratamiento:\n")
shapiro_results <- lapply(glucosa_list, shapiro.test)
shapiro_results

# 2. Comparativa de medias
# Si todos los grupos siguen normalidad -> ANOVA
# Si algún grupo no es normal -> Kruskal-Wallis (no paramétrico)

# Verificar normalidad: extraemos p-values
normal <- sapply(shapiro_results, function(x) x$p.value > 0.05)
cat("\n¿Cada grupo sigue normalidad?\n")
print(normal)

if(all(normal)){
  cat("\nTodos los grupos son normales -> realizamos ANOVA\n")
  anova_result <- aov(Glucosa ~ Tratamiento, data = datos)
  print(summary(anova_result))
} else {
  cat("\nAlgún grupo no sigue normalidad -> realizamos Kruskal-Wallis\n")
  kruskal_result <- kruskal.test(Glucosa ~ Tratamiento, data = datos)
  print(kruskal_result)
}

# Explicación del Paso 11: En este paso evaluamos si los datos de Glucosa por tratamiento siguen una distribución normal. Para ello, utilizamos el test de Shapiro-Wilk (shapiro.test()) en cada grupo de tratamiento.  Si todos los grupos cumplen la normalidad (p-valor > 0.05), realizamos un ANOVA para comparar las medias entre tratamientos. Si algún grupo no sigue normalidad, usamos el test no paramétricode Kruskal-Wallis. Este enfoque nos permite determinar estadísticamente si existen diferenciassignificativas en los niveles de Glucosa entre los distintos tratamientos.

# 12. Realiza un ANOVA sobre la glucosa para cada tratamiento. (1 pt)

# Realizar ANOVA
anova_glucosa <- aov(Glucosa ~ Tratamiento, data = datos)

# Ver resumen del ANOVA
summary(anova_glucosa)

# Opcional: mostrar medias por grupo
cat("\nMedias de Glucosa por Tratamiento:\n")
aggregate(Glucosa ~ Tratamiento, data = datos, FUN = mean)

# Explicación del Paso 12: En este paso realizamos un ANOVA (Análisis de Varianza) para comparar la media de Glucosa entre los distintos tratamientos. Usamos la función aov() con GLucosa ~ Tratamiento,indicando que queremos evaluar cómo varía la Glucosa según el tratamiento. Con summary() obtenemos la tabla de ANOVA con grados de libertad, suma de cuadrados, estadístico F y p-valor, que permite determinar si existen diferencias significativas entre tratamientos. Además, usamos aggregate () para calcular la media de Glucosa por tratamiento, facilitando la interpretación de resultados.





